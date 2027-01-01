# Select the joint-inclusion width on the model pilot.
from pathlib import Path
from common import nested
import numpy as np, json, os, time, csv
import opendp.prelude as dp

dp.enable_features("contrib")
D = json.loads(Path("catalog.json").read_text())
B = 128
N = 1024


def single(i, key):
    cap = np.array(D[key]["capacities"], np.int64)
    G = len(cap)
    M = int(cap.max())
    s = 2 * M
    rng = np.random.default_rng(9137200 + i)
    f = dp.m.make_laplace(
        dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(s)
    )
    x = rng.integers(0, 2, size=(N, B, G), dtype=np.int8)
    noise = np.asarray(f([0] * x.size)).reshape(x.shape)
    rec = []
    arrays = []
    for w in range(2, 129):
        # Given reports, the reference probability of maximum-score outcomes is at least q^(GB).
        # If the cap cannot reach 80%, the plan cannot win this pilot.
        ceiling = 0.05 * np.exp(min(4.0, B * G * np.logaddexp(0.0, -0.5 * w)))
        if ceiling < 0.8:
            continue
        center = (cap[:, None] - w + w * np.arange(2)) ** 2
        y = (cap - w + w * x.astype(np.int64)) ** 2 + noise
        r, d = nested(center, y, x, s=s, e=w * 0.5, a=0.05)
        p = r.mean(axis=0)
        v = np.flatnonzero(p >= 0.8)
        j = int(v[0]) + 1 if len(v) else 129
        rec.append([w, j, p[min(j, 128) - 1], p[5], p[15], p[-1]])
        arrays.append(p)
    best = min(rec, key=lambda r: (r[1], -r[2], r[0]))
    assert best[1] <= 128
    print("choice", key, best, "eligible", len(rec), flush=True)
    np.savez(
        "pilot-" + key + ".npz", power=np.array(arrays), keys=np.array(rec), bit=x, noise=noise
    )
    with open("pilot-" + key + ".csv", "x") as z:
        t = csv.writer(z)
        t.writerow("width first estimate power6 power16 power128".split())
        t.writerows(rec)
    return int(best[0])


choices = {k: single(i, k) for i, k in enumerate(sorted(D))}
Path("choices.json").write_text(json.dumps(choices) + "\n")
print(choices, flush=True)
