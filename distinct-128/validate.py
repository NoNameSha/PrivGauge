import json
import math
from itertools import product
from pathlib import Path

import numpy as np
import scores
from scipy.special import rel_entr

from plans import G, H, L, P, answers, names, run, seed, select


def check(k, p):
    E = L.build128(k, p)
    z = seed("check", k, p)
    rng = np.random.default_rng(z)
    x = rng.integers(0, 2, (96, 6, 8, k), dtype=np.uint8)
    pre = answers(x, p)
    y = pre + rng.geometric(0.63, pre.shape) - rng.geometric(0.63, pre.shape)
    here = run(E, x, y, z)
    L.release128(E)
    if p == 0:
        f = Path("tmp/verify_%d.grid" % k)
        f.write_text(
            (
                "1 "
                + str(k)
                + "\n"
                + "".join(f"{j} {j} {math.comb(k, j)}\n" for j in range(k + 1))
            )
            * G
        )
        ref = scores.evaluate(str(f), False, 0.5, 1.0, z, y, x)[:, :, [0, 2]]
    else:
        import study

        f = Path("tmp") / ("distinct_%s_%s.grid" % (k, p))
        sizes = [2] * p + ([k - 2 * p] if k > 2 * p else [])
        states = list(product(*(range(a + 1) for a in sizes)))
        mult = np.array(
            [math.prod(math.comb(a, b) for a, b in zip(sizes, s)) for s in states]
        )
        centres = np.array([sum(j > 0 for j in s[:p]) + sum(s[p:]) for s in states])
        study.grid(f, sizes, states, mult, centres, 1.0, 0.5, G)
        ref = scores.evaluate(str(f), True, 0.5, 1.0, z, y, x)[:, :, [2, 3]]
    dist = np.abs(here - ref)
    print(
        "reference",
        k,
        p,
        "maximum errors",
        dist.max(axis=(0, 1)),
        "cases > 1e-9",
        np.sum(dist > 1e-9, axis=(0, 1)),
    )
    assert np.allclose(here, ref, atol=1e-9, rtol=0)


for k in [6, 31, 78, 128]:
    check(k, 0)
for p in [1, 2, 3]:
    check(6, p)
f = json.loads(Path("locked.json").read_text())
rates = {}
for ln in Path("pilot.tsv").read_text().splitlines():
    k, p, *v = ln.split()
    k = int(k)
    p = int(p)
    assert (k, p) not in rates
    r = np.array(list(map(float, v))).reshape(-1, 2)
    assert len(r) == (16 if k == 128 else f["check"]) and np.all((0 <= r) & (r <= 1))
    rates[k, p] = r
assert set(rates) == set((k, p) for k in range(1, 129) for p in range(k // 2 + 1))
for typ, keylist in [
    ("fixed", [a for a in rates if a[0] == 128]),
    ("upto", list(rates)),
]:
    for j, s in enumerate(f["choices"][typ]):
        threshold = math.log(2 * H * len(keylist) / 0.05) / P
        choices = [
            (b + 1, k, "distinct_%d_%d" % (k, p), p)
            for k, p in keylist
            for b, r in enumerate(rates[k, p][:, j])
            if r >= 0.80 and rel_entr(r, 0.8) + rel_entr(1 - r, 0.2) >= threshold
        ]
        B, k, _, p = min(choices)
        assert (B, k, p) == (s["B"], s["k"], s["p"])
        print(
            "independent selection",
            typ,
            names[j],
            B,
            k,
            k - p,
            "buyers",
            "qualified at B",
            len([c for c in choices if c[0] == B]),
        )
        print("pilot estimated powers", rates[k, p][0:5, j])
for k, p in f["targets"]:
    for a, b in select(k, p):
        assert len(a) == 10 and len(b) == k
        assert all(b[2 * i][1] == b[2 * i + 1][1] for i in range(p))
        assert len(set(v for r, v in b)) == k - p
print("checks complete")
