import time, csv, sys
from common import nested
from adapters import hit
from pair import Endpoint, TASKS, Path
import numpy as np
import pandas as pd
import os

d = Path(os.environ["CATALOGUE"])


def go(t, k, f):
    e = Endpoint(t, d, False)
    _, a, b, eps, alpha, s = e.profile
    pre = time.perf_counter_ns()
    c = np.asarray([[a, b]], float)
    bits = np.random.default_rng(8942011 + k).integers(0, 2, 256, dtype=np.int8)
    active = time.perf_counter_ns()
    y = np.array([e.execute(int(x), 1)[0] for x in bits])
    data = time.perf_counter_ns()
    r, w = nested(c, y.reshape(1, 256, 1), bits.reshape(1, 256, 1), s=s, e=eps, a=alpha)
    end = time.perf_counter_ns()
    if k >= 0:
        f.writerow([t, k, (active - pre) / 1e3, (end - active) / 1e6, (end - data) / 1e6])


with open("timepairs.csv", "x") as f:
    w = csv.writer(f)
    w.writerow(["task", "trial", "setup_us", "audit_ms", "score_ms"])
    for k in range(-1, 12):
        for j in range(len(TASKS)):
            go(TASKS[(j + k) % len(TASKS)], k, w)
print(pd.read_csv("timepairs.csv").groupby("task").median())
