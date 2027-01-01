#pragma once
// Conditional row predictions with a quota chosen before any truths are used.
// This header is included after the price catalogue and draw types are defined.
struct Adaptive {
    static constexpr int bins = 501; // confidence from .500 to 1
    struct Mass {
        double trials = 0., hits = 0.;
    };
    struct Cutoff {
        int hits;
        double tie;
    };
    struct Prediction {
        int bin;
        bool guess;
        double probability;
    };
    struct Tree {
        // Each level branches on the next row in the chosen price order.
        array<Prediction, 63> node;
    };

    const Centers& centers;
    vector<int> prices;
    vector<int> full_index;
    double null_rate = 1. / (1 + exp(-.5));
    vector<Cutoff> cutoffs;

    Adaptive(const Centers& values, int subset, bool descending = false) : centers(values) {
        for (int i = 0; i < 6; ++i)
            if (subset & (1 << i)) prices.push_back(i);
        if (descending) reverse(prices.begin(), prices.end());
        for (int mask = 0; mask < (1 << prices.size()); ++mask) {
            int index = full ^ subset;
            for (int j = 0; j < int(prices.size()); ++j)
                index |= ((mask >> j) & 1) << prices[j];
            full_index.push_back(index);
        }
        Prob law;
        for (int i = 0; i <= int(prices.size()) * cells; ++i) {
            auto [c, tie] = law.threshold();
            cutoffs.push_back({c, tie});
            law.convolve({{0, 1 - null_rate}, {1, null_rate}});
        }
    }

    void posterior(Tree& tree, array<Mass, bins>& histogram, long long y) const {
        // The leaves are ordered by the low-order bits of the revealed prefix.
        double mass[64];
        double total = 0.;
        int width = int(full_index.size());
        for (int i = 0; i < width; ++i) {
            mass[i] = exp(-abs(y - centers[full_index[i]]) / prediction_scale);
            total += mass[i];
        }
        for (int half = width / 2; half; half /= 2) {
            for (int i = 0; i < half; ++i) {
                double yes = mass[i + half];
                mass[i] += yes;
                double conf = max(yes, mass[i] - yes) / mass[i];
                int bin = clamp(int(floor(1000 * conf)) - 500, 0, bins-1);
                double prob = mass[i] / total;
                tree.node[half - 1 + i] = {bin, yes >= .5 * mass[i], prob};
                histogram[bin].trials += prob;
                histogram[bin].hits += prob * conf;
            }
        }
    }

    int choose_quota(const array<Mass, bins>& histogram) const {
        double m = 0., h = 0., best = 0.;
        int quota = 0;
        for (int b = bins - 1; b + 500 > 1000 * null_rate; --b) {
            if (histogram[b].trials <= 0) continue;
            m += histogram[b].trials;
            h += histogram[b].hits;
            double value = (h - null_rate*m) / sqrt(m);
            if (value > best) {
                best = value;
                quota = int(lround(m));
            }
        }
        return quota;
    }

    double score(const Block& draws, mt19937_64& tie_rng) const {
        array<Mass, bins> histogram{};
        array<Tree, cells> trees;
        int width = int(prices.size());
        for (int j = 0; j < cells; ++j) {
            int present = 0;
            for (int i = 0; i < width; ++i)
                present |= ((draws[j].bits >> prices[i]) & 1) << i;
            long long y = centers[full_index[present]] + draws[j].noise;
            posterior(trees[j], histogram, y);
        }
        int quota = choose_quota(histogram);
        int need = quota, available = cells * width, hits = 0;
        for (int j = 0; j < cells && need; ++j) {
            // Recompute the cutoff before each cell from unopened cells only.
            int threshold = bins - 1;
            double residual = need;
            while (threshold && residual > histogram[threshold].trials) {
                residual -= histogram[threshold].trials;
                --threshold;
            }
            double fraction = histogram[threshold].trials > 0.
                ? min(1., residual / histogram[threshold].trials) : 1.;
            int prefix = 0;
            for (int i = 0; i < width; ++i) {
                const auto& pred = trees[j].node[(1 << i) - 1 + prefix];
                bool selected = pred.bin > threshold ||
                    (pred.bin == threshold && generate_canonical<double, 53>(tie_rng) < fraction);
                bool guess = need > 0 && (selected || need == available);
                bool value = (draws[j].bits >> prices[i]) & 1;
                if (guess) {
                    hits += pred.guess == value;
                    --need;
                }
                --available;
                prefix |= int(value) << i;
            }
            for (int i = 0; i < (1 << width)-1; ++i) {
                const auto& pred = trees[j].node[i];
                histogram[pred.bin].trials -= pred.probability;
            }
        }
        assert(need == 0);
        auto cutoff = cutoffs[quota];
        return hits == cutoff.hits ? cutoff.tie : double(hits > cutoff.hits);
    }
};
