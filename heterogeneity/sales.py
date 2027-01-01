"""Plan a price composition on public simulations, then evaluate on new reports."""
import csv
import json
import math
import os
import sys
from functools import lru_cache
from itertools import product
from pathlib import Path

import duckdb
import numpy as np
from scipy.optimize import brentq
from scipy.special import kl_div

from compare import cross, evaluate_grid, invert, make_grid, report
from native_service import Design, G, seed, writecsv

MENUS = ["001", "002", "012", "022", "122", "222", "006"]
NAMES = ["WN", "Totals", "Nested", "Adaptive"]


class Sales(Design):
    def __init__(self, menu):
        assert menu in MENUS
        self.name = "mix" + menu
        self.op, self.k, self.F, self.d = "sum", sum(map(int, menu)), 20, 165
        self.expr = "sum(least(165,v))"
        self.db = duckdb.connect(":memory:", config={"threads": 1, "temp_directory": os.environ["TMPDIR"]})
        self.db.execute("CREATE TABLE t(g int, rid bigint, v bigint, j int)")
        data = json.loads(Path("sum-menu.json").read_text())
        weights = data["weights"]
        assert weights == [85, 125, 165] and len(data["groups"]) == G
        rows = []
        for g, group in enumerate(data["groups"]):
            cand = [row for cls, n in zip(group["candidates"], map(int, menu)) for row in cls[:n]]
            for j, (rid, v) in enumerate(group["anchors"] + cand):
                rows.append((g, int(rid), int(v), max(-1, j - self.F)))
        assert len(set(r for g, r, v, j in rows)) == G * (self.F + self.k)
        self.db.executemany("INSERT INTO t VALUES (?, ?, ?, ?)", rows)
        bits = np.arange(1 << self.k, dtype=np.int64)
        self.tab = self.query(np.repeat(bits[:, None], G, axis=1))
        self.base = self.tab[0].copy()
        self.weights = np.repeat(weights, list(map(int, menu)))
        mu = sum(((bits >> i) & 1) * u for i, u in enumerate(self.weights))
        assert np.all(self.tab - self.base == mu[:, None])
        assert max(int(np.abs(self.tab - self.tab[bits ^ (1 << i)]).max())
                   for i in range(self.k)) == self.d


def lower(q, n, plans):
    if q <= 0:
        return 0.
    if q == 1:
        return np.exp(-np.log(plans / .05) / n)
    def gap(p):
        return n * (kl_div(q, p) + kl_div(1 - q, 1 - p)) - np.log(plans / .05)

    return brentq(gap, 1e-20, q) if q > 1e-20 and gap(1e-20) > 0 else 0.


def scorer(query, st):
    weights = sorted(set(query.weights))
    sizes = [int(sum(query.weights == u)) for u in weights]
    centers = [int(np.dot(weights, state))
               for state in product(*(range(u + 1) for u in sizes))]
    points = 1 + math.ceil(16 * max(centers) / query.d)

    @lru_cache(maxsize=1)
    def grid(h):
        return make_grid(sizes, centers, h, query.d, points)

    def evaluate(x, y, h):
        z = evaluate_grid(grid(h), x, y, h, query.d, st)
        if len(sizes) == 1:
            assert np.allclose(z[:, :, 0], z[:, :, 1], atol=1e-8)
        return z

    return evaluate


def pilot(menu, query, st, evaluate, n=1024):
    rng = np.random.default_rng(st)
    x = rng.integers(0, 2, (n, 16, G, query.k), dtype=np.uint8)
    z = query.tab[x @ (1 << np.arange(query.k)), np.arange(G)] - query.base
    p = -np.expm1(-1 / query.d)
    y = z + rng.geometric(p, z.shape) - rng.geometric(p, z.shape)
    rates = evaluate(x, y, 50)
    rows = []
    for i, name in enumerate(NAMES):
        curve = rates[:, :, i].mean(0)
        lc = np.asarray([lower(v, n, len(MENUS) * len(NAMES) * 16) for v in curve])
        budget = cross(lc)
        rows.append(dict(menu=menu, m=name, raw=cross(curve), B=budget,
                         p6=curve[5], p16=curve[15], lb=max(lc),
                         selectedLCB=lc[budget - 1] if budget <= 16 else None,
                         selectedP=curve[budget - 1] if budget <= 16 else None))
    return rows


def select():
    out = {}
    for mode, choices in [("restricted", MENUS[:-1]), ("free", MENUS)]:
        rows = []
        for menu in choices:
            with open(f"sum-pilot-{menu}.csv") as source:
                rows.extend(csv.DictReader(source))
        for name in [*NAMES, "PrivGauge"]:
            def match(row):
                if name != "PrivGauge":
                    return row["m"] == name
                return row["m"] == ("Nested" if row["menu"].startswith("00") else "WN")

            win = min(filter(match, rows), key=lambda r: (int(r["B"]), sum(map(int, r["menu"]))))
            out[mode + "-" + name] = win if win["B"] != "99" else None
    Path("reserve.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def run(menu, phase):
    query = Sales(menu)
    st = seed("p0-sales-" + menu + "-" + phase)
    evaluate = scorer(query, st)
    label = "sum-" + phase + "-" + menu
    if phase == "pilot":
        writecsv(label, pilot(menu, query, st, evaluate))
        query.db.close()
        return
    assert phase == "eval" and Path("reserve.json").exists()
    rates = []
    for arm in [1, 2]:
        rng = np.random.default_rng(st + arm)
        x = rng.integers(0, 2, (4096, 16, G, query.k), dtype=np.uint8)
        y = query.release(x @ (1 << np.arange(query.k)), arm)
        rates.append(evaluate(x, y, 50))
        if arm == 1:
            xp, yp = x, y
    query.db.close()
    report(label, NAMES, *rates, *invert(evaluate, xp, yp, 2048, rates[0]))


if __name__ == "__main__":
    if sys.argv[1] == "select":
        select()
    else:
        run(sys.argv[1], sys.argv[2])
