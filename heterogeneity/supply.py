"""Use one candidate per identifier and vary the available identifier count."""
import hashlib
import json
import os
import sys
import time
from math import comb
from pathlib import Path

import duckdb
import numpy as np
from scipy.special import rel_entr
from scipy.stats import t

import scores
from native_service import Design, G, catalog

K = [1, 2, 3, 4, 5, 6, 12]
N, L, B = 8192, 2048, 16
KEYS = ["retail", "click"]
M = 2 * len(K) * len(KEYS)


def seed(s):
    return int.from_bytes(hashlib.sha256(("supply-137-" + s).encode()).digest()[:6], "big")


def ci(x):
    mean = x.mean()
    half = t.isf(.05 / (2 * 56), len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x))
    return [float(v) for v in (mean, mean - half, mean + half)]


def kl_bound(m, up):
    tgt = np.log(2 * 2 * M * B / .05) / N
    a, b = (m, 1.) if up else (0., m)
    for _ in range(50):
        z = (a + b) * .5
        d = rel_entr(m, z) + rel_entr(1. - m, 1. - z)
        if (d > tgt) == up:
            b = z
        else:
            a = z
    return .5 * (a + b)


def first(z):
    return next((i + 1 for i, a in enumerate(z) if a >= .8), 17)


class Supply(Design):
    def __init__(self, ds, k):
        assert ds in KEYS and k in K
        self.op, self.k, self.d = "distinct", k, 1
        self.name, self.expr = f"{ds}_{k}", "count(distinct v)"
        self.db = duckdb.connect(":memory:", config={"threads": 1, "temp_directory": os.environ["TMPDIR"]})
        self.db.execute("CREATE TABLE t(g int, rid bigint, v bigint, j int)")
        data = json.loads((catalog / f"{ds}_ids.json").read_text())
        assert len(data) == G == 8
        rows = []
        for g, r in enumerate(data):
            anchors = r["anchors"]
            cand = (r["paired"][::2] + r["new"])[:k] if k < 12 else r["many"]
            assert len(anchors) == 10 and len(cand) == k
            assert len(set(v for rid, v in anchors + cand)) == k + 10
            for j, (rid, v) in enumerate(anchors + cand):
                rows.append((g, int(rid), int(v), max(-1, j - 10)))
        assert len(set(r for g, r, v, j in rows)) == G * (10 + k)
        self.db.executemany("INSERT INTO t VALUES (?, ?, ?, ?)", rows)
        m = np.repeat(np.arange(1 << k)[:, None], G, axis=1)
        self.tab = self.query(m)
        self.base = self.tab[0].copy()
        assert np.all(self.base == 10)
        assert np.all(self.tab == 10 + np.array([i.bit_count() for i in range(1 << k)])[:, None])
        self.mask_hash = hashlib.sha256(json.dumps(rows).encode()).hexdigest()


def scorer(q, factor):
    path = Path(f"tmp/{q.name}.grid")
    k = q.k
    path.write_text((f"1 {k}\n" + "".join(f"{j} {j} {comb(k,j)}\n" for j in range(k + 1))) * G)
    sd = seed("score-" + q.name + "-" + str(factor))

    def score(x, y, h):
        return scores.evaluate(path, False, h / 100, 1., sd, y, x)[:, :, [0, -1]]

    return score


def test(ds, k):
    from compare import invert

    start = time.monotonic()
    q = Supply(ds, k)
    curves, p, lo, hi = [], [], [], []
    for factor in (1, 2):
        rng = np.random.default_rng(seed("mask-" + q.name + "-" + str(factor)))
        x = rng.integers(0, 2, (N, B, G, k), dtype=np.uint8)
        y = q.release(x @ (1 << np.arange(k)), factor)
        score = scorer(q, factor)
        v = score(x, y, 50)
        p.append(v[:, 5])
        for a in range(2):
            col = v[:, :, a].mean(0)
            low = np.array([kl_bound(z, False) for z in col])
            high = np.array([kl_bound(z, True) for z in col])
            if factor == 1:
                lo.append(first(high))
                hi.append(first(low))
            curves.extend([factor, a, b + 1, round(c, 8), round(low[b], 8), round(high[b], 8)]
                          for b, c in enumerate(col))
        if factor == 1:
            b80 = [first(z) for z in v.mean(0).T]
            mean, risk, cover = invert(score, x, y, L, v)
            assert np.all(risk >= -1e-8) and np.all(risk <= 1.0000001)
    q.db.close()
    values = [("p6", p[0]), ("fp6", p[1]), ("L6", mean), ("risk", risk), ("cover", cover)]
    row = {key: arr.mean(0).tolist() for key, arr in values}
    row.update(task=q.name, b80=b80, lower=lo, upper=hi, rows_hash=q.mask_hash,
               delta=[ci(z[:, 0] - z[:, 1]) for z in [p[0], p[1], mean, -risk]],
               curves=curves, seconds=time.monotonic() - start)
    Path(q.name + ".json").write_text(json.dumps(row))
    print("Completed", q.name, flush=True)


def report():
    def fmt(arr, digits=4):
        return "/".join(f"{a:.{digits}f}" for a in arr)

    print("N", N, "L", L, "G", G, "B", B, "alpha .05, eta .5. 17 = >16. Nested/Adaptive.")
    print("task p6% fp6% B80[limits] L6 shortfall coverage% dL[limits] dPower[limits]")
    for ds in KEYS:
        for k in K:
            s = f"{ds}_{k}"
            row = json.loads(Path(s + ".json").read_text())
            assert row["task"] == s and len(row["curves"]) == 64
            limits = list(zip(row["lower"], row["b80"], row["upper"]))
            assert all(a <= b <= c for a, b, c in limits)

            def pct(key):
                return fmt(np.asarray(row[key]) * 100, 2)

            print(s, pct("p6"), pct("fp6"), "/".join(f"{v}[{a},{b}]" for a, v, b in limits),
                  fmt(row["L6"]), fmt(row["risk"]), pct("cover"), fmt(row["delta"][2]),
                  fmt(np.asarray(row["delta"][0]) * 100, 2))


if __name__ == "__main__":
    if sys.argv[1] == "report":
        report()
    else:
        test(sys.argv[1], int(sys.argv[2]))
