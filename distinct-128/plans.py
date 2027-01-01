import ctypes as ct
import json
import os
import time
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scores
from exp import limit

P = 3072
N = 32768
H = 16
G = 8
names = ["PrivGauge-Nested", "Adaptive"]
pool = json.loads(Path("pool.json").read_text())


def seed(*a):
    return scores.seed("pg-distinct-128-r1:" + ":".join(map(str, a)))


L = ct.CDLL("./score.so")
i = ct.c_int
ptr = ct.c_void_p
L.build128.restype = ptr
L.build128.argtypes = [i, i]
L.release128.argtypes = [ptr]
L.release128.restype = None
L.eval128.argtypes = [ptr, i, i, i, ct.c_uint64] + [ptr] * 5
L.eval128.restype = None


@lru_cache(16)
def ci(n):
    return scores.adaptive_cutoffs(n, 0.5)


def run(engine, x, y, tag):
    n, B, g, k = x.shape
    assert (
        g == 8
        and x.flags["C_CONTIGUOUS"]
        and x.dtype == np.uint8
        and y.shape == (n, B, G)
    )
    y = np.ascontiguousarray(y, np.int32)
    cut, tie = ci(g * B * k)
    r = np.empty((n, B, 2))
    L.eval128(engine, n, B, g, tag, *[a.ctypes.data for a in (x, y, cut, tie, r)])
    assert np.isfinite(r).all() and r.min() >= 0 and r.max() <= 1
    return r


def answers(x, p):
    a = x[..., 2 * p :].sum(-1, dtype=np.int32)
    if p:
        a += np.bitwise_or(x[..., : 2 * p : 2], x[..., 1 : 2 * p : 2]).sum(
            -1, dtype=np.int32
        )
    return a


def select(k, p):
    assert 0 <= 2 * p <= k <= 128
    groups = []
    for group in pool:
        maps = {}
        for rid, v in group["rows"]:
            maps.setdefault(v, []).append(rid)
        pairs = [v for v in sorted(maps) if len(maps[v]) == 2][:p]
        used = set(pairs)
        singles = [v for v in sorted(maps) if v not in used][: k - 2 * p]
        rows = [(r, v) for v in pairs for r in maps[v]] + [
            (maps[v][0], v) for v in singles
        ]
        assert len(rows) == k and len(set(v for r, v in rows)) == k - p
        assert len(set(v for r, v in group["fixed"] + rows)) == 10 + k - p
        groups.append((group["fixed"], rows))
    return groups


def pilot(task):
    k, p, B, rep = task
    start = time.time()
    E = L.build128(k, p)
    rng = np.random.default_rng(seed(k, "pilot", p, rep))
    # Use the same independent masks and simulated noise for the two scores.
    vals = []
    for part in range(P // 384):
        x = rng.integers(0, 2, (384, B, G, k), dtype=np.uint8)
        z = answers(x, p)
        m = -np.expm1(-1.0)
        y = z + rng.geometric(m, z.shape) - rng.geometric(m, z.shape)
        vals.append(run(E, x, y, seed("pilot", rep, k, p, part)))
    L.release128(E)
    a = np.concatenate(vals).mean(0)
    return k, p, a, round(time.time() - start, 3)


def freeze(rates, numkeys):
    nm = 2 * H * numkeys
    final = []
    for m, name in enumerate(names):
        plans = []
        for (k, p), a in rates.items():
            for j, prob in enumerate(a[:, m]):
                if prob < 0.80:
                    continue
                lo = limit(float(prob), P, nm)
                if lo >= 0.80:
                    plans.append(
                        (j + 1, 8 * k, k, "distinct_%d_%d" % (k, p), float(prob), lo, p)
                    )
                    break
        if not plans:
            raise ValueError("None meets target")
        b, _, k, key, prob, lo, p = min(plans)
        tied = [t for t in plans if t[0] == b and t[2] == k]
        final.append(
            dict(
                name=name,
                k=k,
                p=p,
                B=b,
                power=prob,
                lo=lo,
                tied=len(tied),
                npass=sum(t[0] == b for t in plans),
                best=max(tied, key=lambda u: u[4]),
                qualified_p=sorted(t[6] for t in tied),
            )
        )
    return final


def planning():
    allkeys = [(k, p) for k in range(1, 129) for p in range(k // 2 + 1)]
    assert len(allkeys) == 4224
    for k, p in [(128, 64), (128, 0), (128, 1), (6, 0), (6, 3)]:
        select(k, p)
    assert (
        min(
            sum(1 for j, r in enumerate(g["rows"]) if j and r[1] == g["rows"][j - 1][1])
            for g in pool
        )
        >= 64
    )
    start = time.time()
    fixed = {}
    rates = {}
    cpus = int(os.getenv("JOBS", "20"))
    with get_context("fork").Pool(cpus) as workers:
        with open("pilot.tsv", "x") as out:
            for k, p, a, dur in workers.imap_unordered(
                pilot, [(128, p, H, 0) for p in range(65)]
            ):
                fixed[k, p] = a
                print("fixed", k, p, "seconds", dur, "six", a[5], flush=True)
                print(k, p, *a.flatten(), file=out, flush=True)
            f = freeze(fixed, len(fixed))
            print("primary", f, flush=True)
            initial = freeze(fixed, len(allkeys))
            T = max(r["B"] for r in initial)
            print("variable width search through feasible budget", T, flush=True)
            rates.update(fixed)
            keys = [(k, p, T, 0) for k, p in allkeys if k < 128][::-1]
            for k, p, a, dur in workers.imap_unordered(pilot, keys):
                rates[k, p] = a
                print(k, p, *a.flatten(), file=out, flush=True)
                if len(rates) % 200 == 0:
                    print(
                        "considered",
                        len(rates),
                        "of",
                        len(allkeys),
                        "elapsed",
                        round(time.time() - start, 1),
                        flush=True,
                    )
            assert len(rates) == len(allkeys)
            v = freeze(rates, len(allkeys))
            print("secondary", v, flush=True)
            assert all(z["B"] <= T for z in v)
            choices = dict(fixed=f, upto=v)
            targets = sorted({(z["k"], z["p"]) for z in f + v} | {(128, 0), (128, 64)})
            Path("locked.json").write_text(
                json.dumps(dict(choices=choices, targets=targets, check=T), indent=2)
            )
            print(
                "holdout", targets, "elapsed", round(time.time() - start, 1), flush=True
            )


if __name__ == "__main__":
    planning()
