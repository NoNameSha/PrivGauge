from pathlib import Path
import pandas as pd, numpy as np
from decimal import Decimal, ROUND_HALF_UP
from statistics_check import cp, rates, gain


def pr(x):
    return str(Decimal(str(float(x))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def fmt(x):
    return "/".join(pr(v) for v in x)


vc = pd.concat([pd.read_csv(f) for f in sorted(Path(".").glob("common-*.csv"))])
assert len(vc) == 6 * 2 * 2048 * 9
methods = "StatDP StatDP-fixed DP-Sniper DP-Sniper.01 Midpoint Endpoint Nested".split()
for (task, arm), v in vc.groupby(["task", "arm"]):
    z = v.pivot(index="trial", columns="method", values="value")
    assert z.shape == (2048, 9) and z.notna().all().all()
    if arm == 0:
        print(
            task,
            " & ".join(pr(z[k].mean() * 100) for k in methods),
            fmt(gain((z.Nested - z.Endpoint).values, 156)),
            fmt(gain((z.Nested_rand - z.Endpoint_rand).values, 156)),
        )
    else:
        print(
            task,
            "ctrl",
            fmt(cp(z.Nested.values, 156)),
            max(
                [cp(z[k].values, 156)[1] for k in methods]
                + [rates(z[k].values, 156)[1] for k in ("Nested_rand", "Endpoint_rand")]
            ),
        )
print(
    "max ctrl",
    vc[(vc.arm == 1) & vc.method.isin(methods)].groupby(["task", "method"]).value.mean().max(),
)


def large():
    v = pd.concat([pd.read_csv(f) for f in sorted(Path(".").glob("grid-Retail-*.csv"))])
    if len(v) != 256 * 2 * 8 * 5:
        print("await grid", len(v))
        return
    assert v.groupby(["arm", "B", "method"]).size().eq(256).all()
    assert v[["arm", "B", "method", "trial"]].drop_duplicates().shape[0] == len(v)
    print("large grid")
    for (arm, key), z in v.groupby(["arm", "method"]):
        print(arm, key, " ".join(fmt(cp(u.value.values, 80)) for _, u in z.groupby("B")))


if list(Path(".").glob("grid-Retail-*.csv")):
    large()
