"""Score fixed masks at the claim using the original 16-prefix trial design."""
from pathlib import Path
import numpy as np
import pandas as pd
import bound
from risk import limits, crossing, HORIZON

# Retain the wider simultaneous family of the public-input experiment.
TAILS = 22656

def evaluate(plan, arm):
    n = (16384 if plan.endswith("repeat_paired") else
         4096 if "_sn_" not in plan and plan != "retail_sum" else 2048)
    x, y, model, specs = bound.native(plan, n, HORIZON, arm)
    key = bound.seed(plan + "-fixed-rate-" + arm)
    if specs is None:
        scores = bound.run(model, x, y, key, .5)
    else:
        grid = Path("grids") / f"{plan}_050.grid"
        if not grid.exists():
            raise FileNotFoundError("Run invert before rates or build this grid with smoke")
        scores = bound.gs.evaluate(grid, True, .5, model, key, y, x)
    assert scores.shape[:2] == (n, HORIZON)
    v = scores[:,:,[0,-1]]
    assert np.isfinite(v).all() and v.min() >= 0 and v.max() <= 1
    mean = v.mean(axis=0)
    return n, mean, *limits(mean, n, TAILS)

def compare(plan):
    n, p, pl, ph = evaluate(plan, "fault")
    m, f, fl, fh = evaluate(plan, "control")
    assert n == m
    methods = ("WN" if plan.endswith("_paired") else "Nested", "Adaptive")
    for i, method in enumerate(methods):
        lo, b, hi = [crossing(y[:,i]) for y in (ph, p, pl)]
        for j in range(HORIZON):
            yield dict(plan=plan, method=method, n=n, B=j+1,
                       power=p[j,i], power_lo=pl[j,i], power_hi=ph[j,i],
                       fpr=f[j,i], fpr_lo=fl[j,i], fpr_hi=fh[j,i],
                       first=b, earliest=lo, latest=hi)

if __name__ == "__main__":
    df = pd.DataFrame(row for plan in bound.primary for row in compare(plan))
    assert len(df) == 11*2*HORIZON and not df.duplicated(["plan","method","B"]).any()
    df.to_csv("tables/prefixes.csv",index=False)
    print(df.loc[df.B==6,["plan","method","power","fpr","first","earliest","latest"]].to_string(index=False))
