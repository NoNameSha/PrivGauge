from pathlib import Path
import numpy as np, pandas as pd, csv, json
from decimal import Decimal, ROUND_HALF_UP
from statistics_check import gain, rates, cp

src = Path("../pairs")
dfs = pd.concat(
    [pd.read_csv(f, float_precision="round_trip") for f in sorted(src.glob("common-*.csv"))],
    ignore_index=True,
)
assert len(dfs) == 6 * 2 * 2048 * 9 and dfs.B.eq(256).all()
out = []


def pr(x):
    return str(Decimal(str(float(x))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def fmt(a):
    return " ".join(pr(v) for v in a)


for (task, arm), v in dfs.groupby(["task", "arm"]):
    z = v.pivot(index="trial", columns="method", values="value")
    assert z.shape == (2048, 9) and z.notna().all().all()
    for suff in ("", "_rand"):
        e = z["Endpoint" + suff].to_numpy()
        n = z["Nested" + suff].to_numpy()
        assert (n >= z.Nested.to_numpy()).all() and (e >= z.Endpoint.to_numpy()).all()
        er = (rates if suff else cp)(e, 156)
        nr = (rates if suff else cp)(n, 156)
        gr = gain(n - e, 156)
        print(task, "null" if arm else "fault", suff or "_det", fmt(er), fmt(nr), fmt(gr))
        out.append([task, arm, suff or "_det", *er, *nr, *gr])
pd.DataFrame(
    out, columns="task arm cutoff abstain lo_a hi_a nested lo_n hi_n gain lo hi".split()
).to_csv("analysis/randomized.csv", index=False)
