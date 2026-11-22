#pragma once

// The parallel cstat batch summarizer. It needs parallel-cpp, so it lives
// apart from stat.hpp, which bench/gold.cpp includes without it.
//
// morloc signature (see stat.loc):
//   compBatchPar :: ParOpts -> Bool -> [NamedSeq] -> CompBatch

#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>
#include "kernels.hpp"
#include "parallel.hpp"
#include "stat.hpp"

// compBatchPar: the lengths and summed byte histogram of one batch. Each
// span of the parallel schedule counts into its own 256 buckets; the spans
// are then summed, and lowercase folded into uppercase when `ci` is set.
template <class S>
inline CompBatch compBatchPar(const ParOpts& opts, bool ci, const std::vector<S>& xs) {
    const auto spans = mlcpar::ranges(xs.size(), opts);
    CompBatch b;
    b.lengths.resize(xs.size());
    std::vector<std::array<std::uint64_t, 256>> part(spans.size());
    mlcpar::run_spans(opts, spans.size(), [&](std::size_t i) {
        const auto [lo, hi] = spans[i];
        auto& acc = part[i];
        acc.fill(0);
        for (std::size_t j = lo; j < hi; ++j) {
            mosm_kernel::charHistInto(acc.data(), xs[j].bases);
            b.lengths[j] = xs[j].bases.size();
        }
    });
    b.counts.assign(256, 0);
    for (const auto& a : part)
        for (std::size_t k = 0; k < 256; ++k) b.counts[k] += a[k];
    if (ci) b.counts = caseInsensitive(std::move(b.counts));
    return b;
}
