// Use v140's class-free Interval DP cap, adaptive guesses, quota and
// calibration. Compress the pair-first decision tree by the number of already
// observed buyers.
#include "general.cpp"
struct Cell128 {
  Prediction h;
  vector<vector<Choice>> decisions;
  vector<int> score;
  Law ref;
};
Group compressed(int k, int p) {
  Group a;
  a.k = k;
  vector<double> prob{1.};
  for (int i = 0; i < k; i++) {
    auto &row = a.dag.emplace_back();
    bool first = i < 2 * p && i % 2 == 0, second = i < 2 * p && i % 2 == 1;
    int w = prob.size();
    vector<double> f(first ? 2 * w : second ? w / 2 + 1 : w + 1, 0);
    for (int u = 0; u < w; u++) {
      int l = first    ? 2 * u
              : second ? (u + 1) / 2
                       : u,
          r = first    ? 2 * u + 1
              : second ? u / 2 + 1
                       : u + 1;
      row.push_back({l, r, prob[u]});
      f[l] += .5 * prob[u];
      f[r] += .5 * prob[u];
    }
    prob.swap(f);
  }
  assert((int)prob.size() == k - p + 1);
  for (int i = 0; i <= k - p; i++)
    a.center.push_back(i);
  return a;
}
vector<vector<double>> joint128(int k, int p) {
  vector<vector<double>> m(k + 1, vector<double>(k - p + 1, 0));
  m[0][0] = 1;
  for (int b = 0; b < k - p; b++) {
    for (int j = k; j >= 0; j--)
      for (int d = 0; d <= b; d++)
        if (m[j][d]) {
          if (b < p) {
            m[j + 1][d + 1] += 2 * m[j][d];
            m[j + 2][d + 1] += m[j][d];
          } else
            m[j + 1][d + 1] += m[j][d];
        }
  }
  for (auto &v : m) {
    double t = accumulate(v.begin(), v.end(), 0.);
    assert(t > 0);
    for (auto &q : v)
      q /= t;
  }
  return m;
}
struct Engine {
  int k, p;
  Group a;
  vector<Cell128> cache;
  Engine(int K, int P) : k(K), p(P), a(compressed(k, p)), cache(k - p + 1) {
    assert(1 <= k && k <= 128 && 0 <= p && p <= k / 2);
    Intervals model(k, .5);
    auto m = joint128(k, p);
    for (int y = 0; y <= k - p; y++) {
      Cell128 &c = cache[y];
      vector<double> prob(k - p + 1);
      for (int j = 0; j <= k - p; j++)
        prob[j] = exp(-abs(y - j));
      vector<double> lik(k + 1), cum(k + 2);
      for (int j = 0; j <= k; j++) {
        lik[j] = inner_product(m[j].begin(), m[j].end(), prob.begin(), 0.);
        cum[j + 1] = cum[j] + model.prior[j] * lik[j];
      }
      for (auto &f : cum)
        f /= cum.back();
      vector<Interval> items;
      Interval all{0, k + 1, 0, 1, 1};
      model.split({-1, -1, 0, 0, 0}, all, cum.data(), 1, items);
      items.push_back(all);
      double post = 0, q = 0;
      int w = 72;
      c.score.assign(k + 1, -100);
      for (auto v : items) {
        w = clamp(int(nearbyint(12 * log(max(v.p - post, 1e-140) / (v.q - q)))),
                  -72, w);
        for (int j = v.l; j < v.h; j++)
          if (c.score[j] == -100)
            c.score[j] = w;
        if (c.ref.size() && c.ref.back().first == w)
          c.ref.back().second += v.q - q;
        else
          c.ref.emplace_back(w, v.q - q);
        post = v.p;
        q = v.q;
      }
      assert(q == 1. && *min_element(c.score.begin(), c.score.end()) >= -72);
      c.decisions.resize(k);
      array<Bin, 501> bins{};
      for (int j = k - 1; j >= 0; --j) {
        vector<double> next;
        for (Node nd : a.dag[j]) {
          double l = prob[nd.left], r = prob[nd.right], sum = l + r;
          double conf = max(l, r) / sum;
          int z = clamp(int(floor(conf * 1000)) - 500, 0, 500);
          double mass = .5 * sum * nd.prior;
          bins[z].n += mass;
          bins[z].h += mass * conf;
          c.decisions[j].push_back({z, r >= l, mass, conf});
          next.push_back(.5 * sum);
        }
        prob.swap(next);
      }
      for (int i = 0; i <= 500; i++)
        if (bins[i].n > 0)
          c.h.hist.push_back(
              {i, {bins[i].n / prob.front(), bins[i].h / prob.front()}});
      // Check cache against reference routines for every report category.
      array<uint8_t, 128> bits{};
      int obs = 0, st = 0;
      for (int j = 0; j < k; j++) {
        bits[j] = (j * 17 + 3 * y) % 5 < 2;
        obs += bits[j];
      }
      auto pred = forecast(a, y, 1., bits.data());
      assert(pred.hist.size() == c.h.hist.size());
      for (size_t t = 0; t < pred.hist.size(); t++) {
        auto u = pred.hist[t], v = c.h.hist[t];
        assert(u.first == v.first && fabs(u.second.n - v.second.n) < 1e-10 &&
               fabs(u.second.h - v.second.h) < 1e-10);
      }
      for (int j = 0; j < k; j++) {
        auto v = c.decisions[j][st];
        assert(v.bin == pred.path[j].bin && v.guess == pred.path[j].guess);
        auto z = a.dag[j][st];
        st = bits[j] ? z.right : z.left;
      }
      array<Prob, 4> refs;
      array<int, 4> scores{};
      model.score(lik.data(), obs, refs, scores, true);
      assert(c.score[obs] == scores[3]);
      Prob chk;
      chk.convolve(c.ref);
      assert(chk.p == refs[3].p && chk.base == refs[3].base);
    }
  }
};
extern "C" Engine *build128(int k, int p) { return new Engine(k, p); }
extern "C" void release128(Engine *r) { delete r; }
extern "C" void eval128(Engine *e, int n, int b, int g, uint64_t seed,
                        const uint8_t *mask, const int *y, const int *cut,
                        const double *tie, double *out) {
  int k = e->k;
#pragma omp parallel for schedule(dynamic, 16)
  for (int t = 0; t < n; t++) {
    mt19937_64 rng(seed + t);
    vector<Prediction> preds;
    preds.reserve(b * g);
    Prob ref;
    int obs = 0;
    for (int i = 0; i < b; i++) {
      for (int j = 0; j < g; j++) {
        int off = (t * b + i) * g + j;
        auto &c = e->cache[clamp(y[off], 0, k - e->p)];
        const auto *x = mask + (long)off * k;
        int st = 0, J = 0;
        auto &pred = preds.emplace_back();
        pred.hist = c.h.hist;
        pred.path.resize(k);
        for (int a = 0; a < k; a++) {
          auto z = e->a.dag[a][st];
          pred.path[a] = c.decisions[a][st];
          st = x[a] ? z.right : z.left;
          J += x[a];
        }
        ref.convolve(c.ref);
        obs += c.score[J];
      }
      out[(t * b + i) * 2] = decide(ref, obs);
      out[(t * b + i) * 2 + 1] = adaptive(preds, mask + long(t) * b * g * k, k,
                                          1. / (1. + exp(-.5)), cut, tie, rng);
    }
  }
}
