"""Prespecified matched power and size curves, evaluated on separate draws."""

from common import nested
import numpy as np, json, sys, os, time
from pathlib import Path

key = sys.argv[1]
T = time.monotonic()
src = Path("draws") / key
meta = json.loads((src / "meta.json").read_text())
caps = np.array(meta["capacities"], np.int64)
G = len(caps)
N = meta["N"]
B = meta["B"]
s = meta["scales"]["fault"]
assert N == 8192 and B == 128 and s == 2 * max(caps)
choice = json.loads(Path("choices.json").read_text())[key]
target = Path("scores") / key
target.mkdir(parents=True, exist_ok=True)


def load(name):
    return np.load(src / (name + ".npy"), mmap_mode="r")


def emit(path, r, d):
    assert r.shape == d.shape == (N, B) and np.all(d <= r) and np.all(np.isfinite(r))
    np.savez(path, r=r, d=d.astype(np.uint8))
    p = r.mean(axis=0)
    u = np.flatnonzero(p >= 0.80)
    print(
        path.stem,
        round(time.monotonic() - T),
        "B1,6,16,128",
        np.round(p[[0, 5, 15, -1]], 5),
        "80",
        u[0] + 1 if u.size else ">128",
        flush=True,
    )


def main(method, w):
    multi = method == "independent"
    x = load("J" if multi else "bit")
    centers = (caps[:, None] - w + (np.arange(w + 1) if multi else np.arange(2) * w)) ** 2
    assert (centers[:, -1] == caps**2).all()
    e = 0.5 if multi else 0.5 * w
    for arm in ["fault", "correct", "clip", "local"]:
        path = target / (method + "-" + arm + ".npz")
        if path.exists():
            continue
        if arm == "clip" or arm == "local" and caps.min() == caps.max():
            # Clipping [0,m^2] before projection [c_min,c_max] does not change the latter.
            os.link(target / (method + "-correct.npz"), path)
            continue
        z = load(arm)
        r = np.empty((N, B))
        d = np.empty((N, B))
        for i in range(0, N, 512):
            sl = slice(i, i + 512)
            y = (caps - w + (1 if multi else w) * x[sl].astype(np.int64)) ** 2 + z[sl]
            r[sl], d[sl] = nested(centers, y, x[sl], s=s, e=e, a=0.05)
        if w == 128 and not multi:
            assert (r == 0.05).all() and not d.any()
        emit(path, r, d)


for name, w in [("tuned", choice), ("block128", 128), ("one", 1), ("independent", 128)]:
    main(name, w)
print("DONE", key, flush=True)
