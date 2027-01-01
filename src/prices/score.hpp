#pragma once
#include "../legacy.hpp"

#ifndef PG_CELLS
#define PG_CELLS 64
#endif
#ifndef PG_SCALE
#define PG_SCALE 20000
#endif
constexpr int cells = PG_CELLS;
constexpr int masks = 64;
constexpr int full = 63;
constexpr double prediction_scale = PG_SCALE;
using Centers = array<long long, masks>;

struct Layers {
    Law reference;
    array<Law, masks> observed;
};

void append_mass(Law& law, int score, int mass) {
    if (!mass) return;
    assert(mass > 0);
    double probability = ldexp(double(mass), -24);
    if (law.empty() || law.back().first != score)
        law.emplace_back(score, probability);
    else
        law.back().second += probability;
}

void check_mass(const Law& law) {
    double total = 0;
    for (auto [score, probability] : law) total += probability;
    assert(total == 1.);
}

struct Grid {
    Centers center;
    vector<Layers> entries;

    explicit Grid(const string& filename) {
        ifstream file(filename);
        int steps;
        file >> steps;
        assert(file && steps > 0);
        for (auto& value : center) file >> value;
        entries.resize(steps + 1);
        for (Layers& point : entries) {
            int layers;
            file >> layers;
            assert(file && layers > 0);
            for (int layer = 0; layer < layers; ++layer) {
                int weight, mass;
                file >> weight >> mass;
                append_mass(point.reference, weight, mass);
                for (Law& observed : point.observed) {
                    file >> mass;
                    append_mass(observed, weight, mass);
                }
            }
            assert(file);
            check_mass(point.reference);
            for (const Law& law : point.observed) check_mass(law);
        }
    }

    const Layers& lookup(long long y) const {
        int steps = int(entries.size()) - 1;
        double position = double(y - center.front()) / (center.back() - center.front());
        int index = int(llround(clamp(position, 0., 1.) * steps));
        return entries[index];
    }
};

struct Draw {
    int bits;
    long long noise;
};

using Block = array<Draw, cells>;

#include "adaptive.hpp"

double score_grid(const Grid& grid, const Block& draws) {
    Prob ref, observed;
    for (auto [bits, noise] : draws) {
        const auto& cell = grid.lookup(grid.center[bits] + noise);
        ref.convolve(cell.reference);
        observed.convolve(cell.observed[bits]);
    }
    ref.check();
    observed.check();
    auto [cutoff, tie] = ref.threshold();
    return observed.reject(cutoff, tie);
}

// For each subset, the remaining dual matches stay present. Enumerate
// its masks with their true likelihoods before pooling equal totals.
struct PooledInput {
    struct State { int count; long long center; };
    const Centers& centers;
    int candidates;
    Intervals intervals;
    vector<State> states;

    PooledInput(const Centers& values, int subset)
        : centers(values), candidates(subset), intervals(__builtin_popcount(subset), .5) {
        for (int mask = 0; mask <= full; ++mask) {
            if ((mask & candidates) == mask)
                states.push_back({__builtin_popcount(mask), centers[mask | (full ^ candidates)]});
        }
    }

    double score(const Block& draws) const {
        Prob ref;
        int observed = 0;
        for (auto [bits, noise] : draws) {
            long long y = centers[bits | (full ^ candidates)] + noise;
            int truth = __builtin_popcount(bits & candidates);
            double cumulative[8] = {};
            for (auto state : states)
                cumulative[state.count + 1] += exp(-abs(y - state.center) / prediction_scale);
            int end = intervals.k + 1;
            partial_sum(cumulative, cumulative + end + 1, cumulative);
            assert(cumulative[end] > 0.);
            for (int i = 1; i <= end; ++i) cumulative[i] /= cumulative[end];
            vector<Interval> chain;
            Interval empty{-1,-1,0,0,0}, whole{0,end,0,1,1};
            intervals.split(empty, whole, cumulative, 1, chain);
            chain.push_back(whole);
            Law reference;
            int last = 72;
            bool hit = false;
            double prev_p = 0., prev_q = 0.;
            for (const auto& interval : chain) {
                double dp = max(1e-140, interval.p - prev_p);
                double dq = interval.q - prev_q;
                assert(dq > 0.);
                int weight = clamp(int(nearbyint(12 * log(dp/dq))), -72, last);
                if (!hit && interval.l <= truth && truth < interval.h) {
                    observed += weight;
                    hit = true;
                }
                reference.emplace_back(weight, dq);
                prev_p = interval.p;
                prev_q = interval.q;
                last = weight;
            }
            assert(hit);
            ref.convolve(reference);
        }
        ref.check();
        auto [cutoff, tie] = ref.threshold();
        return observed == cutoff ? tie : double(observed > cutoff);
    }
};
