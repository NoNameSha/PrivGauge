"""Auxiliary diagnostic allowing public group-specific noise scales."""

from pathlib import Path
import json, numpy as np, os, csv
from scipy.stats import gamma

for src in sorted(Path("draws").iterdir()):
    meta = json.loads((src / "meta.json").read_text())
    m = np.array(meta["capacities"], np.int64)
    G = len(m)
    N = meta["N"]
    B = meta["B"]
    h = 4 * m - 2
    dst = Path("scores") / src.name
    # If all public caps coincide the original exact test already applies.
    threshold = gamma.ppf(0.05, G * np.arange(1, B + 1)) - np.arange(1, B + 1) * np.sum(1.0 / h)
    for arm in ["fault", "correct", "clip", "local", "pairclip"]:
        output = dst / ("group-" + arm + ".npz")
        if np.all(h == h[0]):
            if not output.exists():
                os.link(dst / ("scale-" + arm + ".npz"), output)
            continue
        load = lambda name: np.load(src / (name + ".npy"), mmap_mode="r")
        v = load("correct" if "clip" in arm else arm)
        J = load("J")
        x = load("bit")
        p = np.empty((N, B), np.uint8)
        for i in range(0, N, 256):
            sl = slice(i, i + 256)
            nz = v[sl].astype(np.int64)
            if "clip" in arm:
                if arm == "clip":
                    centers = (m - 128 + J[sl]) ** 2
                else:
                    centers = np.broadcast_to(m**2, nz.shape).copy()
                    centers[:, :, 0] = (m[0] - 1 + x[sl][:, :, 0].astype(np.int64)) ** 2
                nz = np.clip(centers + nz, 0, m**2) - centers
            z = (np.abs(nz) / h).sum(axis=-1).cumsum(axis=1)
            p[sl] = z < threshold
        np.savez(output, r=p, d=p)
        u = p.mean(axis=0)
        first = np.flatnonzero(u >= 0.8)
        print(
            src.name,
            arm,
            np.round(u[[0, 5, 15, 127]], 5),
            int(first[0] + 1) if first.size else ">128",
            flush=True,
        )
