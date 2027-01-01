"""Independent equal-budget validation on six public SQL workloads."""

import argparse
import csv
import json
import sqlite3
import time
from pathlib import Path
import numpy as np
import opendp.prelude as dp
from adapters import PairTest, Streams, seed_stat

dp.enable_features("contrib")
METHODS = ["PrivGauge", "StatDP", "DP-Sniper", "DP-Sniper.01", "Histogram", "MAP"]
DATA = ["Retail", "Beijing", "Click"]
TASKS = [k + "-" + m for k in DATA for m in ("count", "sum")]


def mechanism(scale):
    return dp.m.make_laplace(
        dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(scale)
    )


class Endpoint:
    """An isolated in-memory SQLite fixture with a local integer-noise sampler."""

    def __init__(self, task, folder, control):
        self.t = time.perf_counter()
        name, query = task.split("-")
        cat = json.loads((folder / (name + ".json")).read_text())
        self.db = sqlite3.connect(":memory:")
        self.db.execute(
            "CREATE TABLE fixed(g INTEGER PRIMARY KEY,L INTEGER,R INTEGER,w INTEGER,c INTEGER)"
        )
        if query == "sum":
            groups = cat["groups"]
            rows = []
            for g, z in enumerate(groups):
                w = max(map(int, z["hist"])) if g == 0 else 0
                rows.append((g, z["L"] - w, z["R"] - int(g == 0), w, z["other"]))
            A, delta = cat["A"], cat["delta"]
        else:
            rows = [
                (i, h - int(i == 0), h - int(i == 0), int(i == 0), 0)
                for i, (key, h) in enumerate(cat["square"])
            ]
            A = cat["square"][0][1]
            delta = 2 * A - 1
        self.db.executemany("INSERT INTO fixed VALUES(?,?,?,?,?)", rows)
        self.cursor = self.db.cursor()
        self.sql = "SELECT (L+w*?1)*(R+(g=0)*?1)+c FROM fixed ORDER BY g"
        self.mu = [self.answer(a) for a in (0, 1)]
        assert self.mu[1][0] - self.mu[0][0] == delta and self.mu[1][1:] == self.mu[0][1:]
        self.profile = (task, self.mu[0][0], self.mu[1][0], 0.5, 0.05, 2.0 * A)
        self.charge = delta if control else A
        self.prefix = time.perf_counter() - self.t
        self.meas = mechanism(2 * self.charge)
        self.setup = time.perf_counter() - self.t

    def answer(self, bit):
        return [v for (v,) in self.cursor.execute(self.sql, (int(bit),))]

    def execute(self, bit, n):
        return [self.meas(self.answer(bit))[0] for _ in range(n)]

    def pools(self, B):
        # Cache pairs of actual complete SQL releases. Store only the changed coordinate.
        # Draw more samples on demand if a tester uses more than the initial allocation.
        return [self.execute(a, (B * 5) // 8) for a in (0, 1)]


class Source:
    def __init__(self, server):
        if type(server) is not Endpoint:
            raise TypeError("Only the built-in SQLite fixture is supported")
        self.server = server
        self.cache = [[], []]

    def read(self):
        counts = [0, 0]

        def draw(a, n):
            i = counts[a]
            j = i + n
            if j > len(self.cache[a]):
                self.cache[a].extend(self.server.execute(a, j - len(self.cache[a])))
            counts[a] = j
            return self.cache[a][i:j]

        return Streams(local_draw=draw)


def run(task, folder, lo, hi, check=False):
    test_budget = [160, 192, 256] if task.endswith("count") else [256, 512, 1024, 2048]
    arms = [Endpoint(task, folder, ctrl) for ctrl in (False, True)]
    assert arms[0].profile == arms[1].profile
    tests = {(b, m): PairTest(arms[0].profile, m, b) for b in test_budget for m in METHODS}
    print(task, arms[0].profile, "groups", len(arms[0].mu[0]), flush=True)
    path = folder / f"pair-{task}-{lo}-{hi}.csv"
    start = time.perf_counter()
    with path.open("x") as file:
        out = csv.writer(file)
        out.writerow(["task", "id", "control", "B", "method", "calls", "reject"])
        for i in range(lo, hi):
            for ctrl in (i % 2, 1 - i % 2):
                service = arms[ctrl]
                src = Source(service)
                seed = 830000000 + TASKS.index(task) * 100000 + i
                for (b, m), test in tests.items():
                    if b > 256 and i >= 1024:
                        continue
                    stream = src.read()
                    if m == "StatDP":
                        seed_stat(seed + b * 10000)
                    result = test.run(stream, np.random.default_rng(seed))
                    assert sum(stream.used) == b, (b, m, stream.used)
                    out.writerow([task, i, ctrl, b, m, b, result])
            if (i - lo + 1) % 32 == 0:
                file.flush()
                print(task, i, time.perf_counter() - start, flush=True)
    print("done", task, time.perf_counter() - start, flush=True)


def timings(task, folder):
    service = Endpoint(task, folder, False)
    service.execute(0, 32)
    service.execute(1, 32)
    with (folder / f"warm-{task}.csv").open("x") as file:
        w = csv.writer(file)
        w.writerow(["task", "method", "trial", "setup_us", "online_ms", "verdict"])
        for i in range(-1, 12):
            for j in range(len(METHODS)):
                m = METHODS[(i + j) % len(METHODS)]
                seed = 837300000 + TASKS.index(task) * 100000 + i
                if m == "StatDP":
                    seed_stat(seed)
                ts = time.perf_counter_ns()
                test = PairTest(service.profile, m, 256)
                tf = time.perf_counter_ns()
                st = Streams(local_draw=service.execute)
                d = test.run(st, np.random.default_rng(seed))
                last = time.perf_counter_ns()
                assert sum(st.used) == 256
                if i >= 0:
                    w.writerow([task, m, i, (tf - ts) / 1e3, (last - tf) / 1e6, d])


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("task", choices=TASKS)
    a.add_argument("folder", type=Path)
    a.add_argument("start", nargs="?", type=int, default=0)
    a.add_argument("end", nargs="?", type=int, default=2048)
    a.add_argument("--time", action="store_true")
    args = a.parse_args()
    if args.time:
        timings(args.task, args.folder)
    else:
        run(args.task, args.folder, args.start, args.end)
