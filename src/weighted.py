"""Prepare common allocations and certified, compressed LP grids for the 24-row SUM study."""

import itertools
from pathlib import Path
from math import prod, comb, ceil, exp, log
import json, time, sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

S = 1 << 24
V = 10**9
U = 1648721271
NAMES = ["Beijing", "Retail", "Click"]
OPTIONS = ["H24", "S2", "S3", "Top24"]


def menus(cat):
    candidates = []
    for g in cat["groups"]:
        d = {int(w): f for w, f in g["hist"].items()}
        high = max(w for w in d if d[w] >= 20)
        base = max(w for w in d if d[w] >= 24)
        assert g["L"] + base * (g["R"] - 1) > cat["A"]
        low = min(
            (w for w in d if w < high and d[w] >= 4), key=lambda w: (abs(3 * w - 2 * high), w)
        )
        mid = min(
            (w for w in d if low < w < high and d[w] >= 2),
            key=lambda w: (abs(2 * w - low - high), w),
        )
        top = max(d)
        n = min(24, d[top])
        choices = {
            "H24": [base] * 24,
            "S2": [low] * 4 + [high] * 20,
            "S3": [low] * 2 + [mid] * 2 + [high] * 20,
            "Top24": [base] * (24 - n) + [top] * n,
        }
        assert all(all(z.count(w) <= d[w] for w in z) for z in choices.values())
        candidates.append(choices)
    result = {}
    for plan in OPTIONS:
        prices = [q[plan] for q in candidates]
        if prices not in result.values():
            result[plan] = prices
    return result


def setup(folder, name):
    cat = json.loads((folder / (name + ".json")).read_text())
    assert cat["name"] == name
    start = time.process_time()
    menu = menus(cat)
    t = time.process_time() - start
    (folder / (name + "-menu.json")).write_text(json.dumps(menu))
    print(name, "menu CPU", t, "rows per group", len(cat["groups"]), "allocations", list(menu))
    for tag, prices in menu.items():
        with (folder / (name + "-" + tag + ".cfg")).open("w") as f:
            print(len(prices), cat["A"], cat["delta"], file=f)
            for g, p in zip(cat["groups"], prices):
                print(g["L"] - sum(p), g["R"] - 24, g["other"], *p, file=f)
    return cat, menu


def space(g, prices):
    vals = sorted(set(prices))
    sizes = [prices.count(price) for price in vals]
    states = list(itertools.product(*[range(k + 1) for k in sizes]))
    mult = [prod(comb(k, j) for j, k in zip(z, sizes)) for z in states]
    assert sum(mult) == S
    L, R = g["L"] - sum(prices), g["R"] - 24
    c = np.array(
        [g["other"] + (L + sum(x * w for x, w in zip(z, vals))) * (R + sum(z)) for z in states],
        dtype=np.int64,
    )
    assert c[-1] == g["other"] + g["L"] * g["R"] and c[0] < c[-1]
    return sizes, states, mult, c


class Pricer:
    def __init__(self, sizes, states, mult, eps=0.5):
        if eps not in (0.5, 1.0):
            raise ValueError("Supported claims are .5 and 1.")
        self.upper = U if eps == 0.5 else 2718281829
        self.m = mult
        n = len(states)
        self.n = n
        index = dict(zip(states, range(n)))
        self.edges = []
        for i, z in enumerate(states):
            for a, k in enumerate(sizes):
                if z[a] < k:
                    j = index[z[:a] + (z[a] + 1,) + z[a + 1 :]]
                    self.edges.extend([(i, j), (j, i)])
        # Scale each outgoing flow variable by the multiplicity of its source.
        row = list(range(n)) * 2
        col = list(range(n)) + [n] * n
        data = [1.0] * n + [-1.0] * n
        for j, (a, b) in enumerate(self.edges):
            row.extend([a, b])
            col.extend([n + 1 + j] * 2)
            data.extend([-1.0, exp(eps) * mult[a] / mult[b]])
        self.mat = coo_matrix((data, (row, col)), shape=(n, n + 1 + len(self.edges))).tocsr()
        self.zeros = np.zeros(n)
        self.tail = np.zeros(len(self.edges))
        self.lps = 0

    def cap(self, f, lam):
        inflow = [0] * self.n
        outflow = [0] * self.n
        for value, (i, j) in zip(lam, self.edges):
            x = max(0, round(float(value) * S * self.m[i]))
            inflow[j] += x
            outflow[i] += x
        return min(
            S,
            max(
                int(f[i]) - ((V * outflow[i] - self.upper * inflow[i]) // (V * self.m[i]))
                for i in range(self.n)
            ),
        )

    def layers(self, post, depth=4):
        def split(l, q, p, r, t, h, d):
            if d > depth or t - q <= 2:
                return []
            slope = (h - p) * S / (t - q)
            if not 0.002 <= slope <= 30:
                return []
            obj = np.concatenate((-post, [slope], self.tail))
            box = list(zip(l / S, r / S)) + [(q / S, t / S)] + [(0.0, None)] * len(self.edges)
            sol = linprog(obj, A_ub=self.mat, b_ub=self.zeros, bounds=box, method="highs")
            self.lps += 1
            if not sol.success:
                raise ValueError(sol.message)
            f = np.clip(np.rint(S * sol.x[: self.n]).astype(np.int64), l, r)
            a = self.cap(f, sol.x[self.n + 1 :])
            z = post @ f / S
            if not (q < a < t and z - p - slope * (a - q) / S > 1e-6):
                return []
            return split(l, q, p, f, a, z, d + 1) + [(f, a, z)] + split(f, a, z, r, t, h, d + 1)

        l = np.zeros(self.n, dtype=np.int64)
        r = np.full(self.n, S, dtype=np.int64)
        chain = split(l, 0, 0.0, r, S, 1.0, 1) + [(r, S, 1.0)]
        old, q, p, w = l, 0, 0.0, 72
        for f, a, z in chain:
            assert q < a and (f >= old).all()
            w = min(w, max(-72, round(12 * log(max(1e-140, z - p) * S / (a - q)))))
            yield w, a - q, f - old
            old, q, p = f, a, z


def publish(folder, name, tag, h=4, depth=4):
    cat = json.loads((folder / (name + ".json")).read_text())
    menu = json.loads((folder / (name + "-menu.json")).read_text())
    if tag not in menu:
        return
    prefix = folder / (name + "-" + tag)
    clock = time.process_time()
    wall = time.perf_counter()
    s = 2 * cat["A"]
    data = []
    with prefix.with_suffix(".grid").open("w") as f:
        for g, prices in zip(cat["groups"], menu[tag]):
            step = time.process_time()
            sizes, states, m, c = space(g, prices)
            solver = Pricer(sizes, states, m)
            intervals = ceil(h * (int(c[-1]) - int(c[0])) / s)
            print(len(c), intervals, *c, file=f)
            for y in np.linspace(c[0], c[-1], intervals + 1):
                prob = np.asarray(m) * np.exp(-np.abs(c - y) / s)
                layers = list(solver.layers(prob / prob.sum(), depth))
                print(len(layers), file=f)
                for weight, mass, diff in layers:
                    print(weight, mass, *diff, file=f)
            data.append(
                dict(
                    g=g["g"],
                    sizes=sizes,
                    states=len(c),
                    points=intervals + 1,
                    lps=solver.lps,
                    cpu_s=time.process_time() - step,
                )
            )
            print(name, tag, g["g"], solver.lps, round(time.process_time() - step, 4), flush=True)
    timing = dict(cpu_s=time.process_time() - clock, wall_s=time.perf_counter() - wall, parts=data)
    prefix.with_suffix(".grid.json").write_text(json.dumps(timing, indent=1))


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    if len(sys.argv) == 2:
        for ds in NAMES:
            setup(dest, ds)
    else:
        publish(dest, sys.argv[2], sys.argv[3])
