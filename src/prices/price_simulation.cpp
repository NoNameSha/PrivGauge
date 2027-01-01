// Six distinct prices, 16 calls on four identical and independent groups.
// Compile with g++ -std=c++17 -O3. Run in the directory containing the grids.
#include "score.hpp"

void simulate(const string& name, int blocks, int seed, double noise_scale,
              const Grid& weighted, const Grid& pooled) {
    vector<PooledInput> plans;
    vector<Adaptive> adaptive;
    for (int subset = 1; subset <= full; ++subset) {
        plans.emplace_back(weighted.center, subset);
        adaptive.emplace_back(weighted.center, subset);
    }
    mt19937_64 tie_rng(seed + 1000);
    mt19937_64 rng(seed);
    geometric_distribution<long long> geom(-expm1(-1. / noise_scale));
    ofstream file(name + ".bin", ios::binary);
    for (int i = 0; i < blocks; ++i) {
        Block draws;
        for (auto& draw : draws) {
            draw.bits = int(rng() & full);
            draw.noise = geom(rng);
            draw.noise -= geom(rng);
        }
        array<double, 128> rejection;
        rejection[0] = score_grid(weighted, draws);
        rejection[1] = score_grid(pooled, draws);
        for (auto& plan : plans)
            rejection[1 + plan.candidates] = plan.score(draws);
        for (int j = 0; j < full; ++j)
            rejection[65 + j] = adaptive[j].score(draws, tie_rng);
        file.write(reinterpret_cast<const char*>(rejection.data()), sizeof(rejection));
        assert(file);
    }
    cout << name << " completed " << blocks << " blocks" << endl;
}

int main() {
    Grid weighted("wn.grid"), pooled("pooled.grid");
    assert(weighted.center == pooled.center);
    long long sensitivity = 0;
    for (int bits = 0; bits <= full; ++bits) {
        for (int j = 0; j < 6; ++j) {
            long long step = weighted.center[bits | (1 << j)] - weighted.center[bits];
            sensitivity = max(step, sensitivity);
        }
    }
    assert(sensitivity > 0);
    simulate("fault", 8192, 772601, prediction_scale, weighted, pooled);
    simulate("control", 2048, 772602, 2. * sensitivity, weighted, pooled);
}
