// Speed of the byte-counting kernels against the loops they replaced, on
// real sequences called one at a time as mosm calls them.
//
// Usage: bench/kernels FASTA [MAX_MB]   (reads at most MAX_MB of bases, 300)

#include "../lib/src/kernels.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

using Bytes = std::vector<std::uint8_t>;
using clk = std::chrono::steady_clock;

__attribute__((noinline)) static std::vector<std::uint64_t> oldCharHist(const Bytes& seq) {
    std::vector<std::uint64_t> counts(256, 0);
    for (std::uint8_t b : seq) counts[b]++;
    return counts;
}

__attribute__((noinline)) static std::uint64_t oldCountIn(const Bytes& chars, const Bytes& seq) {
    std::uint64_t counts[256] = {0};
    for (std::uint8_t b : seq) counts[b]++;
    std::uint64_t k = 0;
    for (std::uint8_t c : chars) k += counts[c];
    return k;
}

__attribute__((noinline)) static std::vector<std::uint64_t> newCharHist(const Bytes& seq) {
    return mosm_kernel::charHist(seq);
}

__attribute__((noinline)) static std::uint64_t newCountIn(const Bytes& chars, const Bytes& seq) {
    return mosm_kernel::countIn(chars, seq);
}

template <class F>
static double once(F f) {
    auto t = clk::now();
    f();
    return std::chrono::duration<double>(clk::now() - t).count();
}

// Best of 7 runs of each, alternating which goes first, so drift in machine
// load falls on both.
template <class F, class G>
static std::pair<double, double> best2(F f, G g) {
    double bf = 1e30, bg = 1e30;
    for (int r = 0; r < 7; ++r) {
        if (r % 2) { bg = std::min(bg, once(g)); bf = std::min(bf, once(f)); }
        else { bf = std::min(bf, once(f)); bg = std::min(bg, once(g)); }
    }
    return {bf, bg};
}

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: %s FASTA [MAX_MB]\n", argv[0]); return 2; }
    const std::size_t cap = (argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 300) << 20;
    std::ifstream in(argv[1]);
    std::vector<Bytes> seqs;
    std::size_t total = 0;
    std::string line;
    while (std::getline(in, line) && total < cap) {
        if (!line.empty() && line[0] == '>') { seqs.emplace_back(); continue; }
        if (seqs.empty()) continue;
        seqs.back().insert(seqs.back().end(), line.begin(), line.end());
        total += line.size();
    }
    const double gb = total / 1e9;
    std::printf("%s: %zu sequences, %.1f MB, mean %.0f bytes\n", argv[1], seqs.size(), total / 1e6,
                seqs.empty() ? 0.0 : double(total) / seqs.size());

    std::uint64_t sink = 0;
    auto hist = [&](auto fn) { return [&, fn] { for (const auto& s : seqs) sink += fn(s)['A']; }; };
    const auto [ho, hn] = best2(hist(oldCharHist), hist(newCharHist));
    std::printf("charHist        old %6.2f GB/s   new %6.2f GB/s   %5.2fx\n", gb / ho, gb / hn, ho / hn);

    for (const char* rule : {"GC", "GGC", "LIV", "ACGTNRYKM", "ATNRYKMBVD", "ACDEFGHIKLMNPQRSTVWY",
                             "ACCGGGTTTTNNNNN",
                             "ACCDDDEEEEFFFFFGGGGGGHHHHHHHIIIIIIIIKKKKKKKKKLLLLLLLLLL"}) {
        const Bytes chars(rule, rule + std::char_traits<char>::length(rule));
        auto count = [&](auto fn) { return [&, fn] { for (const auto& s : seqs) sink += fn(chars, s); }; };
        const auto [co, cn] = best2(count(oldCountIn), count(newCountIn));
        std::printf("countIn %-20.20s old %6.2f GB/s   new %6.2f GB/s   %5.2fx\n", rule, gb / co, gb / cn, co / cn);
    }
    std::fprintf(stderr, "(%llu)\n", (unsigned long long)sink);
}
