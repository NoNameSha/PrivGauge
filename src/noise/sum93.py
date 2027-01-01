from fast93 import *
from scipy.special import kl_div
import pandas as pd, csv
from statistics_check import gain, rates

names = dict(zip(keys, ["Retail", "Clickstream", "Beijing"]))
out = Path("analysis")


def band(p, n, T):
    p = np.clip(p, 0, 1)
    l = np.zeros_like(p)
    r = p.copy()
    L = p.copy()
    R = l + 1

    def outside(v):
        return n * (kl_div(p, v) + kl_div(1 - p, 1 - v)) > np.log(2 * T / 0.05)

    for _ in range(60):
        x = 0.5 * (l + r)
        a = outside(x)
        l = np.where(a, x, l)
        r = np.where(a, r, x)
        y = 0.5 * (L + R)
        b = outside(y)
        L = np.where(b, L, y)
        R = np.where(b, y, R)
    return np.stack((p, l, R), axis=0)


def cross(p):
    pos = np.flatnonzero(p >= 0.80)
    return int(pos[0] + 1) if len(pos) else ">" + str(len(p))


def bands(u, T):
    n, b = u.shape
    assert u.min() >= 0 and u.max() <= 1
    q = band(u.mean(axis=0), n, T)
    assert (q[0] >= q[1]).all() and (q[2] >= q[0]).all()
    for j in [0, 5, b - 1]:
        assert np.max(abs(rates(u[:, j], T) - 100 * q[:, j])) < 1e-6
    return q


def allgrid():
    from grid93 import ks, opts, ng, gg, M, dim, grid_path

    run = []
    T = 2 * sum(dim(k, e) for k in ks for e in opts)
    for e in opts:
        for k in ks:
            data = np.load(grid_path(k, e))
            f, z = [bands(data[x], T) for x in ("fault", "null")]
            assert f.shape == (3, dim(k, e))
            c, lo, hi = [cross(f[j]) for j in [0, 2, 1]]
            assert isinstance(c, int) and lo <= c <= hi
            run.append(
                [
                    e,
                    k,
                    ng,
                    dim(k, e),
                    T,
                    c,
                    lo,
                    hi,
                    *f[:, c - 1] * 100,
                    *z[:, c - 1] * 100,
                    z[0].max() * 100,
                    z[1].max() * 100,
                ]
            )
    q = pd.DataFrame(
        run,
        columns="eps k n cap family B80 lower upper p l h size zl zh maxnull maxnulllower".split(),
    )
    print("grid correction", T, "max size + max lower", q.maxnull.max(), q.maxnulllower.max())
    print(q[["eps", "k", "B80", "lower", "upper"]].to_string(index=False))
    q.to_csv(out / "grid.csv", index=False)


def outpath(j):
    return Path("cached") / (title(*j) + ".npz")


def assemble(strict=False):
    todo = list(jobs())
    assert len(todo) == 101
    T = len(todo) * B
    curves = []
    stats = []
    gains = []
    valid = []
    cached = {}
    for j in todo:
        pk = outpath(j)
        if not pk.exists():
            if strict:
                raise RuntimeError(j)
            continue
        key, arm, sc, ctrl = j
        y = np.load(pk)
        r = y["r"]
        d = y["d"]
        assert r.shape == d.shape == (N, B) and np.all((d <= r) & (d >= 0))
        alt = Path("scores") / pk.name
        if alt.exists():
            z = np.load(alt)
            assert np.array_equal(z["r"], r) and np.array_equal(z["d"], d), j
            valid.append(pk.name)
        u = bands(r, T)
        if (ctrl or arm in ["globalnull", "groupnull"]) and np.max(u[1]) > 0.05:
            print("WARNING control lower endpoint exceeds the target level", key, arm, sc)
        cached[j] = u
        c, l, h = [cross(u[i]) for i in (0, 2, 1)]
        m = base(key)
        sg = scales(key, gen(*j)[0])
        ef = max((2 * m - 1) / sg)
        nv = sum(2 * m - 1 > sg * 0.5)
        dob = [names[key], arm, sc, int(ctrl or arm in ["globalnull", "groupnull"]), T, N, ef, nv]
        stats.append(
            [
                *dob,
                c,
                l,
                h,
                *u[:, 5] * 100,
                *u[:, 29] * 100,
                *u[:, -1] * 100,
                u[0].max() * 100,
                u[1].max() * 100,
            ]
        )
        curves.extend([*dob, b + 1, *u[:, b] * 100] for b in range(B))
    comparisons = []
    for j in todo:
        k, a, f, ctrl = j
        if ctrl or f != "matched":
            continue
        comparisons.append((j, (k, a, "fixed", False)))
    for k in keys:
        for a in (
            "group",
            "rounded",
            "smooth",
            "750",
            "875",
            "1125",
            "1250",
            "1375",
            "1500",
            "1750",
        ):
            if k == keys[-1] and a == "group":
                continue
            comparisons.append(((k, a, "fixed", False), (k, "1000", "fixed", False)))
    assert len(comparisons) == 58
    # Three prespecified operating points. Retrospective, separate family from bands.
    for left, right in comparisons:
        if left not in cached or right not in cached:
            continue
        k, a, f, _ = left
        r = np.load(outpath(left))["r"]
        s = np.load(outpath(right))["r"]
        for b in [6, 30, 128]:
            x = r[:, b - 1] - s[:, b - 1]
            if np.all(x == 0):
                # The conservative range automatically covers identical observations.
                v = [0, -100, 100]
            else:
                v = gain(x, len(comparisons) * 3)
            gains.append([names[k], a, f, right[1], right[2], b, *v])
    labels = "dataset arm scorer null family trials effective_eps violating"
    df = pd.DataFrame(
        stats,
        columns=(
            labels + " B80 lower upper p6 l6 h6 p30 l30 h30 p128 l128 h128 peak max_lower"
        ).split(),
    )
    df.to_csv(out / "summary.csv", index=False, float_format="%.10g")
    pd.DataFrame(curves, columns=(labels + " B power lo hi").split()).to_csv(
        out / "curves.csv", index=False, float_format="%.10g"
    )
    pd.DataFrame(gains, columns="dataset arm scorer vs against B diff lower upper".split()).to_csv(
        out / "paired.csv", index=False, float_format="%.10g"
    )
    print(
        "complete curves",
        len(cached),
        "out of",
        len(todo),
        "matching independent uncached runs",
        len(valid),
    )
    if len(df):
        print(
            df.query("null==0")[
                [
                    "dataset",
                    "arm",
                    "scorer",
                    "violating",
                    "B80",
                    "lower",
                    "upper",
                    "p6",
                    "p30",
                    "p128",
                ]
            ]
            .round(3)
            .to_string(index=False)
        )
        null = df.query("null==1")
        if len(null):
            print(
                "controls:", len(null), "peak", null.peak.max(), "max lower", null.max_lower.max()
            )
    if strict:
        assert len(curves) == T and len(gains) == 174
        (out / "identical.txt").write_text("\n".join(valid) + "\n")


if __name__ == "__main__":
    if "grid" in sys.argv:
        allgrid()
    if "scores" in sys.argv:
        assemble("strict" in sys.argv)
