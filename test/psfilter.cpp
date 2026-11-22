// Tests of psfilterBatch (lib/src/mosm.hpp) against plain loops. Exit
// status 0 when every case agrees.

#include "../lib/src/mosm.hpp"

#include <cstdio>
#include <memory>
#include <stdexcept>
#include <vector>

static int failures = 0;

static void expect(bool ok, const char* what) {
    if (!ok) {
        ++failures;
        std::fprintf(stderr, "psfilterBatch: %s\n", what);
    }
}

// A `next` that hands out the given batches, then empty batches.
template <class A>
static auto source(std::vector<std::vector<A>>& batches) {
    return [&batches, i = std::size_t{0}]() mutable {
        return i < batches.size() ? std::move(batches[i++]) : std::vector<A>{};
    };
}

int main() {
    // Order, a middle batch with no survivors, and the end of the stream at
    // the first empty batch (the batch after it is never pulled).
    {
        std::vector<std::vector<int>> in = {{1, 2, 3, 4}, {5, 7}, {6, 8, 9, 10}, {}, {12}};
        std::vector<std::vector<int>> sunk;
        auto even = [](const std::vector<int>& xs) {
            std::vector<bool> keep;
            for (int x : xs) keep.push_back(x % 2 == 0);
            return keep;
        };
        psfilterBatch(even, source(in), [&](std::vector<int>&& ys) { sunk.push_back(std::move(ys)); });
        expect(sunk == std::vector<std::vector<int>>{{2, 4}, {6, 8, 10}}, "order, empty batches or EOF");
    }

    // A flag count that differs from the batch size throws.
    {
        std::vector<std::vector<int>> in = {{1, 2, 3}};
        bool threw = false;
        try {
            psfilterBatch([](const std::vector<int>&) { return std::vector<bool>{true}; }, source(in),
                          [](std::vector<int>&&) {});
        } catch (const std::runtime_error&) {
            threw = true;
        }
        expect(threw, "flag count mismatch does not throw");
    }

    // A move-only element type: this compiles only if no element is copied.
    {
        std::vector<std::vector<std::unique_ptr<int>>> in(1);
        for (int k = 0; k < 6; ++k) in[0].push_back(std::make_unique<int>(k));
        std::vector<int> seen;
        auto odd = [](const std::vector<std::unique_ptr<int>>& xs) {
            std::vector<bool> keep;
            for (const auto& x : xs) keep.push_back(*x % 2 == 1);
            return keep;
        };
        psfilterBatch(odd, source(in), [&](std::vector<std::unique_ptr<int>>&& ys) {
            for (const auto& y : ys) seen.push_back(*y);
        });
        expect(seen == std::vector<int>{1, 3, 5}, "move-only elements");
    }

    std::printf("psfilter: %d failures\n", failures);
    return failures == 0 ? 0 : 1;
}
