// Differential tests of lib/src/kernels.hpp against the plain loops they
// replace. Exit status 0 when every case agrees.

#include "../lib/src/kernels.hpp"

#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

using Bytes = std::vector<std::uint8_t>;

static std::uint64_t refCountIn(const Bytes& chars, const Bytes& seq) {
    std::uint64_t counts[256] = {0};
    for (std::uint8_t b : seq) counts[b]++;
    std::uint64_t k = 0;
    for (std::uint8_t c : chars) k += counts[c];
    return k;
}

static std::vector<std::uint64_t> refCharHist(const Bytes& seq) {
    std::vector<std::uint64_t> counts(256, 0);
    for (std::uint8_t b : seq) counts[b]++;
    return counts;
}

static int failures = 0;
static long cases = 0;

static void check(const Bytes& chars, const Bytes& seq, const char* what) {
    ++cases;
    const std::uint64_t got = mosm_kernel::countIn(chars, seq), want = refCountIn(chars, seq);
    if (got != want && failures++ < 10) {
        std::fprintf(stderr, "countIn %s: len %zu, %zu chars: got %llu, want %llu\n", what, seq.size(),
                     chars.size(), (unsigned long long)got, (unsigned long long)want);
    }
}

static std::mt19937_64 accRng(20261122);

// charHist, and charHistInto adding to a zero and to a random accumulator.
static void checkHist(const Bytes& seq, const char* what) {
    const std::vector<std::uint64_t> ref = refCharHist(seq);
    ++cases;
    if (mosm_kernel::charHist(seq) != ref && failures++ < 10) {
        std::fprintf(stderr, "charHist %s: len %zu differs\n", what, seq.size());
    }
    for (bool zero : {true, false}) {
        std::vector<std::uint64_t> acc(256, 0), want(256, 0);
        for (std::size_t b = 0; b < 256; ++b) {
            acc[b] = zero ? 0 : accRng() >> 8;
            want[b] = acc[b] + ref[b];
        }
        mosm_kernel::charHistInto(acc.data(), seq);
        ++cases;
        if (acc != want && failures++ < 10) {
            std::fprintf(stderr, "charHistInto %s (%s accumulator): len %zu differs\n", what,
                         zero ? "zero" : "random", seq.size());
        }
    }
}

static Bytes fill(std::mt19937& rng, std::size_t n, const std::string& alphabet) {
    Bytes s(n);
    for (auto& b : s) b = static_cast<std::uint8_t>(alphabet[rng() % alphabet.size()]);
    return s;
}

static Bytes fillAny(std::mt19937& rng, std::size_t n) {
    Bytes s(n);
    for (auto& b : s) b = static_cast<std::uint8_t>(rng());
    return s;
}

static Bytes str(const std::string& s) { return Bytes(s.begin(), s.end()); }

int main() {
    std::mt19937 rng(20261112);
    const std::string acgt = "ACGT", acgtn = "ACGTACGTACGTACGTACGTACGTACGTN";
    const std::string protein = "ACDEFGHIKLMNPQRSTVWY", mixed = "ACGTacgtN";
    const std::vector<Bytes> sets = {
        str(""), str("G"), str("GC"), str("GGC"), str("GCgc"), str("ACGTN"), str("ACGTNRYK"),
        str("ACGTNRYKM"), str("ACDEFGHIKL"), Bytes{0x00}, Bytes{0xFF, 0x00, 'A'}, str("XZ"),
        Bytes(300, 'A'), str("AAAACCG"),
        str("ACDEFGHIKLMNPQRSTVWYacgtnBJOUXZ*"), str("ACDEFGHIKLMNPQRSTVWYacgtnBJOUXZ*-"),
        str("AACCGGTTNNRRYYKKMM"), str("AACCGGTTNRYKMBVDHW"),
        str("ACGTNRYKMBVDHWSUacgt"), str("ACGTNRYKMBVDHWSUacgtn"), str("ACGTNRYKMBVDHWSUAC"),
        str("ACCGGGTTTTNNNNN"),
    };

    // Every length to 300 at every start offset, so tails and unaligned
    // loads are all covered.
    for (const std::string* alpha : {&acgt, &acgtn, &protein, &mixed}) {
        const Bytes big = fill(rng, 300 + 16, *alpha);
        for (std::size_t off = 0; off < 16; ++off) {
            for (std::size_t len = 0; len <= 300; ++len) {
                const Bytes seq(big.begin() + off, big.begin() + off + len);
                checkHist(seq, "exhaustive");
                for (const Bytes& set : sets) check(set, seq, "exhaustive");
            }
        }
    }
    for (std::size_t len = 0; len <= 300; ++len) {
        const Bytes seq = fillAny(rng, len);
        checkHist(seq, "any bytes");
        for (const Bytes& set : sets) check(set, seq, "any bytes");
    }

    // Around the lane-counter flush (255 blocks of 16 bytes), and runs that
    // fill a lane on every step.
    for (std::size_t len : {255u * 16 - 1, 255u * 16, 255u * 16 + 1, 255u * 16 * 2 + 15, 255u * 16 * 7 + 3}) {
        checkHist(Bytes(len, 'A'), "all A");
        checkHist(fill(rng, len, acgt), "flush acgt");
        for (const Bytes& set : sets) {
            check(set, Bytes(len, 'A'), "all A");
            check(set, fill(rng, len, acgt), "flush acgt");
        }
    }

    // The 16-block window: impure blocks before, at and after it, and
    // alphabets that switch inside one sequence.
    for (std::size_t bad : {0u, 1u, 2u, 3u, 15u, 16u, 17u, 40u}) {
        for (std::size_t nbad : {1u, 2u, 3u, 4u}) {
            Bytes seq = fill(rng, 16 * 64 + 7, acgt);
            for (std::size_t j = 0; j < nbad; ++j) {
                const std::size_t at = (bad + j * 2) * 16 + 5;
                if (at < seq.size()) seq[at] = 'N';
            }
            checkHist(seq, "window");
        }
    }
    {
        Bytes a = fill(rng, 5000, acgt), b = fill(rng, 5000, protein);
        Bytes ab = a; ab.insert(ab.end(), b.begin(), b.end());
        Bytes ba = b; ba.insert(ba.end(), a.begin(), a.end());
        checkHist(ab, "acgt then protein");
        checkHist(ba, "protein then acgt");
        Bytes last = fill(rng, 4096, acgt); last[4095] = 'N';
        checkHist(last, "impure last block");
        for (const Bytes& set : sets) { check(set, ab, "switch"); check(set, ba, "switch"); }
    }

    // Long sequences, and random differential cases.
    checkHist(fill(rng, 10u << 20, acgtn), "10 MB");
    check(str("GC"), fill(rng, 10u << 20, acgt), "10 MB");
    for (int t = 0; t < 100000; ++t) {
        const std::size_t len = rng() % 10000;
        const int kind = static_cast<int>(rng() % 4);
        const Bytes seq = kind == 0 ? fill(rng, len, acgt)
                        : kind == 1 ? fill(rng, len, acgtn)
                        : kind == 2 ? fill(rng, len, protein)
                                    : fillAny(rng, len);
        Bytes set = fillAny(rng, rng() % 40);
        if (rng() % 2) for (auto& b : set) b = static_cast<std::uint8_t>(acgtn[b % acgtn.size()]);
        if (t % 8 == 0) checkHist(seq, "fuzz");
        check(set, seq, "fuzz");
    }

#ifdef MOSM_KERNEL_SSE2
    const char* path = "sse2";
#else
    const char* path = "scalar";
#endif
    std::printf("kernels (%s): %ld cases, %d failures\n", path, cases, failures);
    return failures == 0 ? 0 : 1;
}
