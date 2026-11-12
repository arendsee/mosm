// Conventional baseline for the mosm benchmarks: read FASTA (plain, .gz via
// zlib, or .zst via libzstd) in batches of at least 1 MiB of payload, run the
// same per-sequence work as mosm, and print the same output.
// Stage times go to stderr as
//   GOLD <cmd> read=<s> inner=<s> out=<s> total=<s> n=<records> batches=<k>
//
// usage: gold read|decomp|filter|stat|cstat|cut FILE [opts]
//   filter [-l N] [-s N] [-c "GC > .5"]   cut A:B   cstat -p
#include "stat.hpp"

#include <zlib.h>
#include <zstd.h>

#include <chrono>
#include <cstdio>
#include <cstring>
#include <memory>
#include <optional>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;
static double secs(Clock::duration d) { return std::chrono::duration<double>(d).count(); }

struct Rec {
    std::string ann;
    std::vector<std::uint8_t> bases;
};
using Batch = std::vector<Rec>;

// Byte sources --------------------------------------------------------------

struct Source {
    virtual ~Source() = default;
    virtual size_t read(char* buf, size_t n) = 0;  // 0 at EOF
};

struct RawSource : Source {
    FILE* f;
    explicit RawSource(const char* p) : f(std::fopen(p, "rb")) { if (!f) throw std::runtime_error("open"); }
    ~RawSource() override { std::fclose(f); }
    size_t read(char* b, size_t n) override { return std::fread(b, 1, n, f); }
};

struct GzSource : Source {
    gzFile g;
    explicit GzSource(const char* p) : g(gzopen(p, "rb")) {
        if (!g) throw std::runtime_error("gzopen");
        gzbuffer(g, 1 << 20);
    }
    ~GzSource() override { gzclose(g); }
    size_t read(char* b, size_t n) override {
        int r = gzread(g, b, static_cast<unsigned>(n));
        if (r < 0) throw std::runtime_error("gzread");
        return static_cast<size_t>(r);
    }
};

struct ZstdSource : Source {
    FILE* f;
    ZSTD_DCtx* d;
    std::vector<char> in;
    ZSTD_inBuffer ib{nullptr, 0, 0};
    bool eof = false;
    explicit ZstdSource(const char* p)
        : f(std::fopen(p, "rb")), d(ZSTD_createDCtx()), in(ZSTD_DStreamInSize()) {
        if (!f) throw std::runtime_error("open");
    }
    ~ZstdSource() override { ZSTD_freeDCtx(d); std::fclose(f); }
    size_t read(char* b, size_t n) override {
        ZSTD_outBuffer ob{b, n, 0};
        while (ob.pos == 0) {
            if (ib.pos == ib.size) {
                if (eof) return 0;
                size_t got = std::fread(in.data(), 1, in.size(), f);
                if (got == 0) { eof = true; return 0; }
                ib = {in.data(), got, 0};
            }
            size_t r = ZSTD_decompressStream(d, &ob, &ib);
            if (ZSTD_isError(r)) throw std::runtime_error(ZSTD_getErrorName(r));
        }
        return ob.pos;
    }
};

static std::unique_ptr<Source> openSource(const std::string& p) {
    auto ends = [&](const char* s) {
        size_t k = std::strlen(s);
        return p.size() >= k && p.compare(p.size() - k, k, s) == 0;
    };
    if (ends(".gz")) return std::make_unique<GzSource>(p.c_str());
    if (ends(".zst")) return std::make_unique<ZstdSource>(p.c_str());
    return std::make_unique<RawSource>(p.c_str());
}

// FASTA batch reader: memchr over a 1 MiB block buffer -------------------------

struct FastaReader {
    std::unique_ptr<Source> src;
    std::vector<char> buf = std::vector<char>(1 << 20);
    size_t pos = 0, len = 0;
    bool eof = false;
    bool have = false;  // a header has been read and `cur` is open
    Rec cur;

    explicit FastaReader(const std::string& p) : src(openSource(p)) {}

    bool fill() {
        if (eof) return false;
        len = src->read(buf.data(), buf.size());
        pos = 0;
        if (len == 0) eof = true;
        return len > 0;
    }

    // Append bytes up to the next '\n' (consumed) to out; false at EOF with nothing read.
    template <class Out>
    bool line(Out& out) {
        bool any = false;
        for (;;) {
            if (pos == len && !fill()) return any;
            any = true;
            const char* s = buf.data() + pos;
            const char* e = static_cast<const char*>(std::memchr(s, '\n', len - pos));
            size_t n = e ? static_cast<size_t>(e - s) : len - pos;
            size_t m = n;
            if (m && s[m - 1] == '\r') --m;
            out.insert(out.end(), s, s + m);
            pos += n + (e ? 1 : 0);
            if (e) return true;
        }
    }

    int peek() {
        if (pos == len && !fill()) return -1;
        return static_cast<unsigned char>(buf[pos]);
    }

    // Next batch of >= target payload bytes; empty at EOF.
    Batch next(size_t target = 1u << 20) {
        Batch b;
        size_t bytes = 0;
        for (;;) {
            int c = peek();
            if (c < 0) break;
            if (c == '\n' || c == '\r') { ++pos; continue; }
            if (c == '>') {
                if (have) {
                    bytes += cur.ann.size() + cur.bases.size();
                    b.push_back(std::move(cur));
                    cur = Rec{};
                    if (bytes >= target) { ++pos; have = true; line(cur.ann); return b; }
                }
                ++pos;
                have = true;
                line(cur.ann);
            } else {
                if (!have) throw std::runtime_error("sequence before header");
                line(cur.bases);
            }
        }
        if (have) { b.push_back(std::move(cur)); cur = Rec{}; have = false; }
        return b;
    }
};

static std::string toFasta(const Batch& rs) {
    std::string out;
    size_t t = 0;
    for (auto& r : rs) t += r.ann.size() + r.bases.size() + 3;
    out.reserve(t);
    for (auto& r : rs) {
        out.push_back('>');
        out.append(r.ann);
        out.push_back('\n');
        out.append(reinterpret_cast<const char*>(r.bases.data()), r.bases.size());
        out.push_back('\n');
    }
    return out;
}

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: gold CMD FILE [opts]\n"); return 2; }
    const std::string cmd = argv[1], path = argv[2];
    auto T0 = Clock::now();
    Clock::duration tread{}, tinner{}, tout{};
    size_t n = 0, nb = 0;

    if (cmd == "decomp") {
        auto s = openSource(path);
        std::vector<char> b(1 << 20);
        size_t tot = 0, k;
        while ((k = s->read(b.data(), b.size())) > 0) tot += k;
        tread = Clock::now() - T0;
        n = tot;
    } else {
        std::optional<std::uint64_t> lt, st;
        std::string comp;
        long cutA = 0, cutB = -1;
        for (int i = 3; i < argc; ++i) {
            std::string a = argv[i];
            if (a == "-l") lt = std::stoull(argv[++i]);
            else if (a == "-s") st = std::stoull(argv[++i]);
            else if (a == "-c") comp = argv[++i];
            else if (a == "-p") {}
            else if (cmd == "cut") { auto c = a.find(':'); cutA = std::stol(a.substr(0, c)); cutB = std::stol(a.substr(c + 1)); }
        }
        // composition rule parsed once
        std::vector<std::uint8_t> chars;
        std::string op = "<=";
        double limit = 1.0;
        if (!comp.empty()) {
            char cs[64], o[4];
            std::sscanf(comp.c_str(), "%63s %3s %lf", cs, o, &limit);
            chars.assign(cs, cs + std::strlen(cs));
            op = o;
        }
        const int opk = op == "<" ? 0 : op == ">" ? 1 : op == ">=" ? 2 : 3;
        auto keep = [&](const Rec& r) {
            const size_t sz = r.bases.size();
            if (lt && !(sz > *lt)) return false;
            if (st && !(sz < *st)) return false;
            if (comp.empty()) return true;
            std::uint64_t cnt[256] = {0};
            for (std::uint8_t b : r.bases) cnt[b]++;
            std::uint64_t k = 0;
            for (std::uint8_t c : chars) k += cnt[c];
            const double f = static_cast<double>(k) / static_cast<double>(sz);
            switch (opk) {
                case 0: return f < limit;
                case 1: return f > limit;
                case 2: return f >= limit;
                default: return f <= limit;
            }
        };

        FastaReader rd(path);
        std::vector<std::tuple<std::string, std::uint64_t>> lens;
        std::vector<std::uint64_t> acc(256, 0);
        long idx = 0;
        for (;;) {
            auto t = Clock::now();
            Batch b = rd.next();
            tread += Clock::now() - t;
            if (b.empty()) break;
            ++nb;
            n += b.size();
            t = Clock::now();
            if (cmd == "filter") {
                Batch outb;
                for (auto& r : b) if (keep(r)) outb.push_back(std::move(r));
                tinner += Clock::now() - t;
                t = Clock::now();
                if (!outb.empty()) { std::string s = toFasta(outb); std::fwrite(s.data(), 1, s.size(), stdout); }
                tout += Clock::now() - t;
            } else if (cmd == "cut") {
                Batch outb;
                for (auto& r : b) { if (idx >= cutA && (cutB < 0 || idx < cutB)) outb.push_back(std::move(r)); ++idx; }
                tinner += Clock::now() - t;
                t = Clock::now();
                if (!outb.empty()) { std::string s = toFasta(outb); std::fwrite(s.data(), 1, s.size(), stdout); }
                tout += Clock::now() - t;
                if (cutB >= 0 && idx >= cutB) break;
            } else if (cmd == "stat") {
                for (auto& r : b) lens.emplace_back(r.ann, r.bases.size());
                tinner += Clock::now() - t;
            } else if (cmd == "cstat") {
                std::vector<std::vector<std::uint64_t>> hs;
                hs.reserve(b.size());
                for (auto& r : b) hs.push_back(caseInsensitive(charHist(r.bases)));
                acc = addHistBatch(acc, hs);
                tinner += Clock::now() - t;
            } else if (cmd != "read") {
                std::fprintf(stderr, "unknown command\n");
                return 2;
            } else {
                tinner += Clock::now() - t;
            }
        }
        auto t = Clock::now();
        if (cmd == "stat") statsSummary(lens);
        if (cmd == "cstat") statsProportionTotal(acc);
        std::fflush(stdout);
        tout += Clock::now() - t;
    }
    std::fprintf(stderr, "GOLD\t%s\tread=%.3f\tinner=%.3f\tout=%.3f\ttotal=%.3f\tn=%zu\tbatches=%zu\n",
                 cmd.c_str(), secs(tread), secs(tinner), secs(tout), secs(Clock::now() - T0), n, nb);
    return 0;
}
