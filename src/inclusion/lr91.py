"""Optional check for a *known* input-independent product Laplace family.
Use the likelihood ordering (group scales vs fault), with a conservative size
threshold from continuous exponentials. Outside the named family no DP guarantee.
"""

from pathlib import Path
import json, csv, numpy as np, os
from scipy.stats import nbinom, gamma
from scipy.special import gammainc, gammaincc
from scipy.optimize import brentq
from scipy.signal import fftconvolve
from scipy.integrate import quad


def threshold(b, w):
    # w_i Gamma(b,1) = mixture of Gamma(b+k,min w) for k~NegBin(b,min w/w_i).
    g = len(w)
    r = w.min()
    mix = np.ones(1)
    for pp in r / w:
        if pp >= 1:
            continue
        J = int(nbinom.isf(1e-15, b, pp))
        assert nbinom.sf(J, b, pp) < 1.2e-15
        mix = fftconvolve(mix, nbinom.pmf(np.arange(J + 1), b, pp))
    assert abs(mix.sum() - 1) < 1e-11 and mix.min() > -1e-12
    grid = b * g + np.arange(len(mix))

    def cdf(x):
        # gammainc(shape,t) = Pr(Poisson(t) >= shape), integer shape
        return mix @ gammainc(grid, x / r)

    q = brentq(lambda t: cdf(t) - 0.04999, 0, w.sum() * b)
    if b in [1, 2, 3, 4, 5, 6, 8, 10, 16, 64, 128]:
        mu = w.sum() * b
        sd = np.sqrt(w @ w * b)
        x = (q - mu) / sd

        def term(u):
            if u == 0:
                return -x
            return np.imag(np.exp(-1j * u * q / sd - b * np.log(1.0 - 1j * u * w / sd).sum())) / u

        c2 = 0.5 - quad(term, 0, 150, epsabs=1e-11, epsrel=1e-11, limit=300)[0] / np.pi
        assert abs(c2 - 0.04999) < 1e-7, (b, c2)
    return q


for src in sorted(Path("draws").iterdir()):
    meta = json.loads((src / "meta.json").read_text())
    m = np.array(meta["capacities"], np.int64)
    G = len(m)
    N = meta["N"]
    B = meta["B"]
    h = 4 * m - 2
    s = meta["scales"]["fault"]
    w = h / s - 1.0
    dst = Path("scores") / src.name
    if np.all(h == h[0]):
        for arm in ["fault", "correct", "clip", "local", "pairclip"]:
            file = dst / ("weighted-" + arm + ".npz")
            if not file.exists():
                os.link(dst / ("scale-" + arm + ".npz"), file)
        continue
    assert np.min(w) > 0
    edges = np.array([threshold(b, w) for b in range(1, B + 1)])
    np.savetxt(dst / "weighted-cuts.txt", edges, fmt="%.16g")
    print(src.name, "critical", edges[:6], flush=True)
    load = lambda name: np.load(src / (name + ".npy"), mmap_mode="r")
    for arm in ["fault", "correct", "clip", "local", "pairclip"]:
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
            z = ((np.abs(nz) + 1) * (w / h)).sum(axis=2).cumsum(axis=1)
            p[sl] = z < edges
        np.savez(dst / ("weighted-" + arm + ".npz"), r=p, d=p)
        u = p.mean(axis=0)
        first = np.flatnonzero(u >= 0.8)
        print(
            src.name,
            arm,
            np.round(u[[0, 5, 15, 127]], 5),
            int(first[0] + 1) if first.size else ">128",
            flush=True,
        )
