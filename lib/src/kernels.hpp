#pragma once

// Byte-counting kernels for countIn and charHist(Into). Each has a portable
// scalar path and, where SSE2 is available (every x86-64), a vector path
// that counts 16 bytes per step in 8-bit lane counters, widened by psadbw
// at most every 255 steps. MOSM_FORCE_SCALAR selects the scalar path, for
// testing it.

#include <cstddef>
#include <cstdint>
#include <vector>

#if defined(__SSE2__) && defined(__x86_64__) && !defined(MOSM_FORCE_SCALAR)
#define MOSM_KERNEL_SSE2 1
#include <emmintrin.h>
#endif

namespace mosm_kernel {

#ifdef MOSM_KERNEL_SSE2
// Bytes among the first n - n % 16 of `p` equal to any of the `nt` targets.
inline std::uint64_t countAnyBlocks(const std::uint8_t* p, std::size_t n,
                                    const std::uint8_t* targets, int nt) {
    __m128i t[8];
    for (int j = 0; j < nt; ++j) t[j] = _mm_set1_epi8(static_cast<char>(targets[j]));
    const __m128i zero = _mm_setzero_si128();
    __m128i total = zero;
    std::size_t i = 0;
    while (i + 16 <= n) {
        __m128i acc = zero;
        for (int r = 0; r < 255 && i + 16 <= n; ++r, i += 16) {
            const __m128i v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(p + i));
            __m128i m = _mm_cmpeq_epi8(v, t[0]);
            for (int j = 1; j < nt; ++j) m = _mm_or_si128(m, _mm_cmpeq_epi8(v, t[j]));
            acc = _mm_sub_epi8(acc, m);
        }
        total = _mm_add_epi64(total, _mm_sad_epu8(acc, zero));
    }
    return static_cast<std::uint64_t>(_mm_cvtsi128_si64(total))
         + static_cast<std::uint64_t>(_mm_cvtsi128_si64(_mm_unpackhi_epi64(total, total)));
}
#endif

// Occurrences in `seq` of the bytes of `chars`, each counted once per time
// it appears in `chars`.
inline std::uint64_t countIn(const std::vector<std::uint8_t>& chars,
                             const std::vector<std::uint8_t>& seq) {
    const std::uint8_t* p = seq.data();
    const std::size_t n = seq.size();

#ifdef MOSM_KERNEL_SSE2
    // A rule of up to 8 bytes is counted by compare, one pass per distinct
    // weight; a byte matches at most one target, so the bytes of one pass
    // share a counter. Longer rules, and rules of more than 2 distinct
    // weights, take the histogram below.
    if (chars.size() <= 8 && n >= 16) {
        std::uint8_t byte[8];
        std::uint32_t weight[8];
        int nd = 0;
        for (std::uint8_t c : chars) {
            int d = 0;
            while (d < nd && byte[d] != c) ++d;
            if (d < nd) { weight[d]++; continue; }
            byte[nd] = c;
            weight[nd++] = 1;
        }
        std::uint8_t pass_bytes[2][8];
        std::uint32_t pass_weight[2] = {0, 0};
        int pass_n[2] = {0, 0};
        int passes = 0;
        for (int d = 0; d < nd && passes <= 2; ++d) {
            int q = 0;
            while (q < passes && pass_weight[q] != weight[d]) ++q;
            if (q == passes) {
                if (++passes > 2) break;
                pass_weight[q] = weight[d];
            }
            pass_bytes[q][pass_n[q]++] = byte[d];
        }
        if (nd == 0) return 0;
        if (passes <= 2) {
            std::uint64_t k = 0;
            for (int q = 0; q < passes; ++q) {
                k += pass_weight[q] * countAnyBlocks(p, n, pass_bytes[q], pass_n[q]);
            }
            for (std::size_t i = n - n % 16; i < n; ++i) {
                for (int d = 0; d < nd; ++d) {
                    if (p[i] == byte[d]) { k += weight[d]; break; }
                }
            }
            return k;
        }
    }
#endif

    std::uint64_t counts[256] = {0};
    for (std::size_t i = 0; i < n; ++i) counts[p[i]]++;
    std::uint64_t k = 0;
    for (std::uint8_t c : chars) k += counts[c];
    return k;
}

// Add the byte counts of `seq` to the 256 buckets at `c`. Runs of A, C, G
// and T are counted 16 bytes at a time; a 16-byte block holding any other
// byte is counted byte by byte. When 2 of the first 16 blocks hold other
// bytes (protein, lowercase), the rest is counted byte by byte.
inline void charHistInto(std::uint64_t* c, const std::vector<std::uint8_t>& seq) {
    const std::uint8_t* p = seq.data();
    const std::size_t n = seq.size();
    std::size_t i = 0;

#ifdef MOSM_KERNEL_SSE2
    if (n >= 64) {
        const __m128i tA = _mm_set1_epi8('A'), tC = _mm_set1_epi8('C');
        const __m128i tG = _mm_set1_epi8('G'), tT = _mm_set1_epi8('T');
        const __m128i zero = _mm_setzero_si128();
        __m128i sA = zero, sC = zero, sG = zero, sT = zero;
        std::size_t blocks = 0, impure = 0;
        bool vector_path = true;
        while (vector_path && i + 16 <= n) {
            __m128i aA = zero, aC = zero, aG = zero, aT = zero;
            for (int r = 0; r < 255 && i + 16 <= n; ++r, i += 16) {
                if (impure == 2 && blocks <= 16) { vector_path = false; break; }
                ++blocks;
                const __m128i v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(p + i));
                const __m128i mA = _mm_cmpeq_epi8(v, tA), mC = _mm_cmpeq_epi8(v, tC);
                const __m128i mG = _mm_cmpeq_epi8(v, tG), mT = _mm_cmpeq_epi8(v, tT);
                const __m128i any = _mm_or_si128(_mm_or_si128(mA, mC), _mm_or_si128(mG, mT));
                if (_mm_movemask_epi8(any) != 0xFFFF) {
                    ++impure;
                    for (int q = 0; q < 16; ++q) c[p[i + q]]++;
                    continue;
                }
                aA = _mm_sub_epi8(aA, mA); aC = _mm_sub_epi8(aC, mC);
                aG = _mm_sub_epi8(aG, mG); aT = _mm_sub_epi8(aT, mT);
            }
            sA = _mm_add_epi64(sA, _mm_sad_epu8(aA, zero)); sC = _mm_add_epi64(sC, _mm_sad_epu8(aC, zero));
            sG = _mm_add_epi64(sG, _mm_sad_epu8(aG, zero)); sT = _mm_add_epi64(sT, _mm_sad_epu8(aT, zero));
        }
        auto sum = [](__m128i x) {
            return static_cast<std::uint64_t>(_mm_cvtsi128_si64(x))
                 + static_cast<std::uint64_t>(_mm_cvtsi128_si64(_mm_unpackhi_epi64(x, x)));
        };
        c['A'] += sum(sA); c['C'] += sum(sC); c['G'] += sum(sG); c['T'] += sum(sT);
    }
#endif

    for (; i < n; ++i) c[p[i]]++;
}

// 256-bucket byte histogram of `seq`.
inline std::vector<std::uint64_t> charHist(const std::vector<std::uint8_t>& seq) {
    std::vector<std::uint64_t> counts(256, 0);
    charHistInto(counts.data(), seq);
    return counts;
}

}  // namespace mosm_kernel
