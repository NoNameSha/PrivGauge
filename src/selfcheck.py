"""Check scoring, scale selection and calibration on small simulated inputs."""

from pathlib import Path
import os, subprocess, json
import numpy as np
import opendp.prelude as dp
from common import nested
from weighted import Pricer, S
from statistics_check import rates, gain


def main():
    if not __debug__:
        raise RuntimeError("Leave Python assertions enabled.")
    src = Path(os.environ["SRC"])
    for f in src.rglob("*.py"):
        compile(f.read_bytes(), str(f), "exec")
    for f in src.parent.rglob("*.sh"):
        subprocess.run(["bash", "-n", str(f)], check=True)
    dp.enable_features("contrib")
    rng = np.random.default_rng(42)
    g, k = 2, 128
    m = np.asarray([180, 160], np.int64)
    c = (m[:, None] - k + np.arange(k + 1)) ** 2
    x = rng.binomial(k, 0.5, (16, 4, g))
    scale = 2.0 * float(m[0])
    mech = dp.m.make_laplace(
        dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=scale
    )
    y = (m - k + x) ** 2 + np.asarray(mech([0] * x.size)).reshape(x.shape)
    r, d = nested(c, y, x, s=scale, e=0.5, a=0.05)
    assert r.shape == (16, 4) and (r >= d).all()
    # The two implementations consume the very same trial bank.
    Path("catalog.json").write_text(json.dumps({}))
    from fast93 import run

    z = run(c, y, x, np.full(g, scale))
    np.testing.assert_allclose(z, np.stack([r, d], axis=-1), atol=2e-11, rtol=1e-11)
    import compute93

    assert hasattr(compute93, "run")
    from fit95 import fit, verify

    reports = np.ascontiguousarray(y, np.float64)
    centers = np.ascontiguousarray(c, np.float64)
    estimate = fit(reports, centers, scale)
    verify(reports, centers, scale, estimate)
    for name in (
        "libpair95",
        "libchoose95",
        "dual93",
        "weighted_eval",
        "conservative",
        "chain91",
        "poly91",
        "variable",
    ):
        import ctypes

        ctypes.CDLL(str(Path(os.environ["BUILD"]) / (name + ".so")))
    from payment_screen import isotonic_error
    from itertools import product, combinations_with_replacement
    from fractions import Fraction
    from math import comb

    for steps in product(range(5), repeat=2):
        raw = [0, steps[0], sum(steps)]
        exact = min(
            Fraction(sum(comb(2, j) * (raw[j] - z[j]) ** 2 for j in range(3)), 4)
            for z in combinations_with_replacement(range(9), 3)
            if max(z[1] - z[0], z[2] - z[1]) <= 2
        )
        assert isotonic_error(raw, 2) == exact
    post = np.asarray([0.10, 0.20, 0.25, 0.45])
    p = Pricer([1, 1], [(0, 0), (0, 1), (1, 0), (1, 1)], [1] * 4)
    layers = list(p.layers(post))
    assert sum(a for _, a, _ in layers) == S
    assert np.all(sum(v for _, _, v in layers) == S)
    assert p.lps > 0
    vals = np.linspace(0, 1, 32)
    for stat in (rates(vals, 4), gain(vals - 0.5, 2)):
        assert stat[1] <= stat[0] <= stat[2]
    print("Source, syntax, Laplace draws, count kernels, LP mass and interval checks passed.")


if __name__ == "__main__":
    main()
