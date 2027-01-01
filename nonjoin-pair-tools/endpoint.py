"""Public Retail neighboring inputs and call-accounted tests."""
import json
import os
import sqlite3
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
import opendp.prelude as dp
from scipy.special import expit
from scipy.stats import binom, hypergeom
from statdp import hypotest, selectors, _hypergeom
from adapters import PairTest, Streams, hit, seed_stat
from score import nested

dp.enable_features("contrib")
TASKS = ("count", "distinct", "sum")
TOOLS = ("StatDP", "StatDP-fixed", "DP-Sniper", "DP-Sniper.01", "Histogram")
SCORERS = ("Nested-rand", "Nested", "Abstention-rand", "Abstention")
BUDGETS = (6, 96, 128, 160, 192, 224, 256, 320, 384, 512, 640, 768, 896, 1024)
SMOKE = os.environ.get("SMOKE", "0") == "1"
JOBS = int(os.environ.get("JOBS", "8"))
if not (1 <= JOBS <= 8):
    raise ValueError("Set JOBS to an integer between 1 and 8.")
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

try:
    from scipy.special._ufuncs import _hypergeom_sf
except ImportError:
    _hypergeom_sf = None


@lru_cache(maxsize=100000)
def tail(nx, ny, n):
    if nx == 0 or ny == n:
        return 1.0
    if _hypergeom_sf is None:
        return float(hypergeom.sf(nx - 1, 2*n, n, nx + ny))
    return float(_hypergeom_sf(nx - 1, n, nx + ny, 2*n))


def statdp_pvalue(cx, cy, eps, n):
    """Preserve StatDP's 200 independent thinnings, grouping equal terms."""
    values, counts = np.unique(np.random.binomial(cx, 1 / np.exp(eps), 200),
                               return_counts=True)
    return sum(tail(int(i), int(cy), int(n)) * j for i, j in zip(values, counts)) / 200


hypotest.test_statistics = selectors.test_statistics = statdp_pvalue


def check_tails():
    rng = np.random.default_rng(981320)
    for n in (1, 3, 7, 32, 95, 128, 192, 256, 384, 512):
        for _ in range(100):
            x, y = map(int, rng.integers(n + 1, size=2))
            assert abs(tail(x, y, n) - _hypergeom.sf(x - 1, 2*n, n, x+y)) < 1e-8


class Service:
    """Each neighboring pair differs only in its first group's first candidate."""
    def __init__(self, task):
        self.task = task
        self.delta = 1000 if task == "sum" else 1
        self.db = sqlite3.connect(":memory:")
        self.db.execute("CREATE TABLE cat(g INT, id INT, uid INT, price INT, keep INT)")
        path = Path(os.environ["CATALOGUES"])
        records = []
        if task != "sum":
            groups = json.loads((path / "retail_ids.json").read_text())
            for g, group in enumerate(groups):
                candidates = group["many" if task == "count" else "paired"]
                assert len(group["anchors"]) == 10
                assert len(candidates) == (12 if task == "count" else 6)
                if task == "distinct":
                    assert candidates[0][1] == candidates[1][1]
                for i, (rid, uid) in enumerate(candidates):
                    # Neither neighbor contains the other order from this buyer.
                    if g == 0 and i == 1 and task == "distinct":
                        continue
                    records.append((g, rid, uid, 0, int(g != 0 or i != 0)))
                for rid, uid in group["anchors"]:
                    records.append((g, rid, uid, 0, 1))
        else:
            groups = json.loads((path / "retail_sum.json").read_text())["groups"]
            for g, group in enumerate(groups):
                assert len(group["candidates"]) == 12 and len(group["anchors"]) == 20
                for i, (rid, price) in enumerate(group["candidates"]):
                    assert price >= self.delta
                    records.append((g, rid, 0, price, int(g != 0 or i != 0)))
                for rid, price in group["anchors"]:
                    assert 0 < price < self.delta
                    records.append((g, rid, 0, price, 1))
        assert len(groups) == 8 and sum(row[-1] == 0 for row in records) == 1
        assert len(set(row[1] for row in records)) == len(records)
        self.db.executemany("INSERT INTO cat VALUES(?,?,?,?,?)", records)
        expr = {"count": "COUNT(*)", "distinct": "COUNT(DISTINCT uid)",
                "sum": "SUM(MIN(price,1000))"}[task]
        self.sql = "SELECT " + expr + " FROM cat WHERE keep OR ? GROUP BY g ORDER BY g"
        self.mu = [self.answer(i) for i in (0, 1)]
        assert len(self.mu[0]) == 8 and self.mu[0][1:] == self.mu[1][1:]
        assert self.mu[1][0] - self.mu[0][0] == self.delta
        self.profile = (task, self.mu[0][0], self.mu[1][0], 0.5, 0.05, self.delta)
        self.noise = [
            dp.m.make_laplace(dp.vector_domain(dp.atom_domain(T="i64")),
                              dp.l1_distance(T="i64"), scale=float(z * self.delta))
            for z in (1, 2)]
        for i, measure in enumerate(self.noise):
            assert measure.map(self.delta) <= 1 / (i + 1)
        self.arm = 0

    def answer(self, bit):
        return [x[0] for x in self.db.execute(self.sql, (int(bit),))]

    def draw(self, bit, n):
        return [self.noise[self.arm](self.answer(bit))[0] for _ in range(n)]

    def batch(self, bit, n):
        return self.noise[self.arm]([self.mu[bit][0]] * n)


def setup(name, profile, budget):
    if name in ("StatDP-fixed", "Abstention", "Nested"):
        return name
    test = PairTest(profile, name, budget)
    if budget == 6 and name.startswith("DP-Sniper"):
        # Spend one training call per side, two on the cutoff and two on confirmation.
        test.cfg.n = 2
    return test


def run(test, profile, b, streams, seed):
    method = test if isinstance(test, str) else test.method
    _, lo, hi, eps, alpha, scale = profile
    rng = np.random.default_rng(seed)
    if method == "StatDP-fixed":
        threshold = (lo + hi + eps * scale) / 2
        k = [int((streams.m(i, b // 2) > threshold).sum()) for i in (0, 1)]
        seed_stat(seed + 17)
        value = statdp_pvalue(max(k), min(k), eps, b // 2) <= alpha
    elif method in ("Abstention", "Nested"):
        mask = rng.integers(0, 2, b, dtype=np.int8)
        report = streams.masked(mask)
        if method == "Abstention":
            value = hit(report, mask, lo, hi, eps, alpha)
        else:
            value = nested([[lo, hi]], report.reshape(1, b, 1),
                           mask.reshape(1, b, 1), scale, eps, alpha)[0][0, -1]
    else:
        seed_stat(seed + 31)
        value = test.run(streams, rng)
    assert sum(streams.used) == b, (method, streams.used, b)
    return float(value)


def timing(task):
    service = Service(task)
    methods = TOOLS + ("Abstention", "Nested")
    timings = {m: [] for m in methods}
    for i in range(-1, 1 if SMOKE else 12):
        for j in range(len(methods)):
            name = methods[(i+j) % len(methods)]
            stream = Streams(local_draw=service.draw)
            started = time.perf_counter()
            test = setup(name, service.profile, 256)
            ready = time.perf_counter()
            run(test, service.profile, 256, stream, 1029+i)
            end = time.perf_counter()
            if i >= 0:
                timings[name].append([(ready-started)*1e6, (end-ready)*1e3])
    return [(task, name, len(times), *np.median(times, axis=0))
            for name, times in timings.items()]
