"""Frozen fixed-pair adapters. A caller is charged for every draw including probes."""

from pathlib import Path
import sys, types
import numpy as np
from scipy.stats import binom, beta
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
import numba
from statdp.selectors import select_event
from statdp.hypotest import hypothesis_test, test_statistics
from dpsniper.attack.dpsniper import DPSniper
from dpsniper.classifiers.stable_classifier import StableClassifier
from dpsniper.classifiers.classifier_factory import ClassifierFactory
from dpsniper.search.ddconfig import DDConfig

# Load the original histogram tester and its dependencies directly. Do not initialize
# unrelated Vizier, neural or dataset-generator backends in the package __init__.
import os

base = Path(os.environ["TOOLS"]) / "gdp/python/dp_auditorium/dp_auditorium"
for name, d in [("dp_auditorium", base), ("dp_auditorium.testers", base / "testers")]:
    mod = types.ModuleType(name)
    mod.__path__ = [str(d)]
    sys.modules[name] = mod
from dp_auditorium.testers.histogram_tester import HistogramTester
from dp_auditorium.configs.property_tester_config import HistogramPropertyTesterConfig
from dp_auditorium.configs.privacy_property import ApproximateDp


@numba.njit
def seed_stat(s):
    np.random.seed(s)


class Serial:
    _processes = 1

    def imap_unordered(self, fn, it):
        return map(fn, it)


class Logistic(StableClassifier):
    """Use the DP-Sniper classifier interface, a single normalized feature and a CPU logit."""

    def __init__(self):
        super().__init__(normalize_input=True)
        self.est = LogisticRegression(solver="lbfgs", tol=1e-8, max_iter=100)

    def _train(self, g):
        ((a, y),) = list(g)
        self.est.fit(a, y)

    def _predict_probabilities(self, x):
        return self.est.predict_proba(x)[:, 0]


def lower(k, n, a):
    return beta.ppf(a, k, n - k + 1) if k else 0.0


def upper(k, n, a):
    return beta.isf(a, k + 1, n - k) if k < n else 1.0


def hit(y, x, lo, hi, eps, alpha, allbit=False):
    select = np.ones(y.shape, dtype=bool) if allbit else (y <= lo) | (y >= hi)
    guess = y > (lo + hi) / 2
    n = select.sum()
    h = np.count_nonzero(select & (guess == x))
    return int(binom.sf(h - 1, n, expit(eps)) <= alpha)


class Streams:
    def __init__(self, pools=None, local_draw=None):
        self.pools = pools
        self.local_draw = local_draw
        self.used = [0, 0]

    def m(self, a, n):
        i = int(a)
        j = self.used[i]
        self.used[i] += n
        v = self.local_draw(i, n) if self.local_draw else self.pools[i][j : j + n]
        assert len(v) == n, (i, n, j, len(v))
        return np.asarray(v, dtype=float)

    def scalar(self, unused, d):
        i = int(d)
        j = self.used[i]
        self.used[i] += 1
        return float(self.local_draw(i, 1)[0] if self.local_draw else self.pools[i][j])

    def masked(self, x):
        if self.local_draw:
            self.used = [len(x) - int(x.sum()), int(x.sum())]
            return np.asarray([self.local_draw(int(k), 1)[0] for k in x])
        y = np.empty(len(x))
        for a in (0, 1):
            keep = x == a
            y[keep] = self.m(a, int(keep.sum()))
        return y


class PairTest:
    def __init__(self, profile, method, b):
        self.name, self.method, self.b = profile[0], method, b
        lo, hi, eps, alpha, s = profile[1:]
        self.lo, self.hi, self.eps, self.alpha = lo, hi, eps, alpha
        self.half = b // 2
        if method == "StatDP":
            self.pool = Serial()
            self.search = max(1, b // 8)
            self.confirm = (b - 2) // 2 - self.search
            assert self.confirm > 0
        if method in ("DP-Sniper", "DP-Sniper.01"):
            k = max(1, b // 8)
            q = max(1, b // 4)
            self.confirm = (b - 2 * k - q) // 2
            assert self.confirm > 0
            self.cfg = DDConfig(
                c=(0.01 if method.endswith(".01") else 0.25),
                n_train=k,
                n=q,
                n_check=self.confirm,
                n_final=self.confirm,
                confidence=1 - alpha,
                n_processes=1,
            )
            self.factory = ClassifierFactory(Logistic)
        if method == "Histogram":
            self.threshold = (lo + hi + eps * s) / 2
            self.hist = HistogramTester(
                HistogramPropertyTesterConfig(
                    True, 2, 0.0, 1.0, ApproximateDp(epsilon=eps, delta=0.0)
                )
            )

    def run(self, stream, rng):
        a, e, b = self.alpha, self.eps, self.b
        if self.method in ("PrivGauge", "MAP"):
            x = rng.integers(0, 2, b, dtype=np.int8)
            y = stream.masked(x)
            verdict = hit(
                y, x, self.lo, self.hi, e, a, self.name == "scalar" or self.method == "MAP"
            )
        elif self.method == "StatDP":
            # Term 1 includes one output-type probe. Confirmation includes another.
            l, r, kw, event = select_event(
                stream.scalar, [(0, 1, {})], e, self.search, self.pool, quiet=True
            )
            p = hypothesis_test(
                stream.scalar, l, r, kw, event, e, self.confirm, self.pool, report_p2=False
            )
            verdict = p <= a
        elif self.method in ("DP-Sniper", "DP-Sniper.01"):
            chosen = DPSniper(stream, self.factory, self.cfg).best_attack(1, 0)
            n = self.confirm

            def freq(i):
                probs = chosen.check(stream.m(i, n))
                return int(np.count_nonzero(rng.random(n) < probs))

            k, j = freq(1), freq(0)
            verdict = lower(k, n, a / 2) > np.exp(e) * upper(j, n, a / 2)
        elif self.method == "Histogram":
            x, y = ((stream.m(i, self.half) >= self.threshold).astype(int) for i in (1, 0))
            h = self.hist
            verdict = max(h.estimate_lower_bound(x, y, a / 2), h.estimate_lower_bound(y, x, a / 2))
            verdict = h.reject_property(verdict)
        else:
            raise ValueError(self.method)
        assert b - 1 <= sum(stream.used) <= b, (b, stream.used)
        return int(verdict)
