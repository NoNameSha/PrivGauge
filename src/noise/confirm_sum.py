import confirm93 as h
from sum93 import bands, names, cross
import numpy as np, pandas as pd, json, sys
from statistics_check import gain
from pathlib import Path

out = Path("analysis")


def run(strict):
    T = len(h.keys) * len(h.agents) * h.B * 2
    P = len(h.keys) * len(h.agents) * 3
    assert T == 11520 and P == 135
    stats = []
    curves = []
    paired = []
    for k in h.keys:
        for tag in h.agents:
            src = tag
            if k == "Beijing_station":
                src = {"group": "1000", "groupnull": "globalnull"}.get(tag, tag)
            files = [h.path(k, src, a) for a in ("1000", "1500")]
            if not all(f.exists() for f in files):
                if strict:
                    raise RuntimeError([str(f) for f in files])
                continue
            isnull = tag.endswith("null")
            x, y = (np.load(f) for f in files)
            a, b = x["half"], y["half"]
            v = x["r"]
            w = a + b - a * b
            assert np.all(v >= a) and np.all(y["r"] >= b)
            assert w.min() >= 0 and w.max() <= 1 + 1e-14 and np.all(w + 1e-14 >= np.maximum(a, b))
            w = np.minimum(w, 1)
            for model, u in [("single", v), ("combined", w)]:
                q = bands(u, T)
                if isnull and q[1].max() >= 0.05:
                    print("WARNING control lower endpoint reaches the target level", k, tag)
                c, l, r = [cross(q[i]) for i in (0, 2, 1)]
                common = [names[k], tag, model, int(isnull), T, h.N]
                stats.append(
                    [
                        *common,
                        c,
                        l,
                        r,
                        *q[:, 5] * 100,
                        *q[:, 29] * 100,
                        *q[:, 127] * 100,
                        q[0].max() * 100,
                        q[1].max() * 100,
                    ]
                )
                curves.extend([*common, j + 1, *q[:, j] * 100] for j in range(128))
            for j in [6, 30, 128]:
                diff = w[:, j - 1] - v[:, j - 1]
                rr = gain(diff, P) if not np.all(diff == 0) else np.array([0.0, -100.0, 100.0])
                paired.append([names[k], tag, j, *rr])
    common = "dataset arm scorer null family n"
    df = pd.DataFrame(
        stats,
        columns=(
            common + " B80 lower upper p6 l6 h6 p30 l30 h30 p128 l128 h128 peak max_lower"
        ).split(),
    )
    df.to_csv(out / "confirm.csv", index=False, float_format="%.10g")
    pd.DataFrame(curves, columns=(common + " B power lo hi").split()).to_csv(
        out / "confirm_curves.csv", index=False, float_format="%.10g"
    )
    pd.DataFrame(paired, columns="dataset arm B diff lower upper".split()).to_csv(
        out / "confirm_paired.csv", index=False, float_format="%.10g"
    )
    print("completed holdout curves", len(df))
    if len(df):
        print(
            df.query("null==0")[
                ["dataset", "arm", "scorer", "B80", "lower", "upper", "p6", "p30", "p128"]
            ]
            .round(3)
            .to_string(index=False)
        )
        null = df.query("null==1")
        if len(null):
            print("controls", len(null), "peak", null.peak.max(), "max lower", null.max_lower.max())
    if strict:
        assert len(curves) == T and len(paired) == P


if __name__ == "__main__":
    run("strict" in sys.argv)
