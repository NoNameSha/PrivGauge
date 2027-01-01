"""Appendix D.4. Isolated, single-process timings for the public designs."""

import csv
import json
import os
import resource
import statistics
import subprocess
import sys
import time
from math import ceil
from pathlib import Path


def point(k, h, count=9):
    import numpy as np
    from grid_study import structure
    from weighted import Pricer

    sizes = [4, k - 4] if h == 2 else [1] * (h - 1) + [k - h + 1]
    price = [51 + (49 * i) // (h - 1) for i in range(h)]
    rows = [(p, 1) for p, n in zip(price, sizes) for _ in range(n)]
    total = 100 * (4096 - k) + sum(a for a, b in rows)
    g = dict(L=total, R=4096, rows=rows)
    t = time.perf_counter()
    sizes, states, m, c, _ = structure(g)
    solver = Pricer(sizes, states, m)
    sigma = 819200.0
    grid = ceil(4 * (int(c[-1]) - int(c[0])) / sigma)
    center = grid // 2
    setup = time.perf_counter() - t
    samples = []
    for j in range(center - count // 2, center + count // 2 + 1):
        y = c[0] + j * (c[-1] - c[0]) / grid
        t = time.perf_counter()
        p = np.asarray(m) * np.exp(-abs(c - y) / sigma)
        list(solver.layers(p / p.sum(), 4))
        samples.append(1000 * (time.perf_counter() - t))
    mem = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    return [*solver.mat.shape, setup, statistics.mean(samples), mem, solver.lps]


def timing():
    root = Path(os.environ["BUILD"])
    with open("times.csv", "x") as f, open("medians.csv", "x") as output:
        header = "score width groups_or_classes run rows columns setup_s sweep_s ms_per_unit peak_MiB lps".split()
        raw = csv.writer(f)
        med = csv.writer(output)
        raw.writerow(header)
        med.writerow(header)
        for k, g in [(128, 1), (128, 32), (2048, 1)]:
            v = []
            for i in range(3):
                r = subprocess.check_output(
                    [root / "scaling", str(k), str(g), str(i), "64"], text=True
                )
                t = list(map(float, r.strip().split(",")))
                v.append(t)
                raw.writerow(["Nested", k, g, i, k + 1, "", *t, ""])
                f.flush()
            med.writerow(
                ["Nested", k, g, "median", k + 1, "", *map(statistics.median, zip(*v)), ""]
            )
        for k, h in [(128, 2), (24, 2), (24, 6), (24, 9), (10, 10)]:
            v = []
            for i in range(3):
                a = json.loads(
                    subprocess.check_output(
                        [sys.executable, "-B", __file__, str(k), str(h)], text=True
                    )
                )
                v.append(a)
                raw.writerow(["WN", k, h, i, *a[:3], "", *a[3:]])
                f.flush()
            t = list(map(statistics.median, zip(*v)))
            med.writerow(["WN", k, h, "median", *t[:3], "", *t[3:]])


if __name__ == "__main__":
    if len(sys.argv) == 1:
        timing()
    else:
        print(json.dumps(point(*map(int, sys.argv[1:]))))
