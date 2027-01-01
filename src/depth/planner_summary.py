import math, csv
from scipy.optimize import brentq
from scipy.special import kl_div

with open("planning.csv") as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 96
for r in rows:
    y = float(r["validated"])
    assert 0 <= y <= 1 or int(r["B"]) == 33
    func = lambda p: 2048 * (kl_div(y, p) + kl_div(1 - y, 1 - p)) - math.log(2 * 96 / 0.05)
    r["lo"] = brentq(func, 0, y) if y > 0 else 0
    r["hi"] = brentq(func, y, 1) if 0 <= y < 1 else 1
with open("plan_limits.csv", "w") as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys())
    w.writeheader()
    w.writerows(sorted(rows, key=lambda r: (r["seed"], r["policy"])))
with open("plan_totals.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(["eps", "policy", "recommended", "calls", "cpu_s", "cells", "verified80", "min_lo"])
    for e in ["0.5", "1"]:
        for p in ["Fixed", "Nested", "Binary"]:
            group = [r for r in rows if r["policy"] == p and r["eps"] == e]
            assert len(group) == 16
            a = [r for r in group if int(r["B"]) <= 32]
            w.writerow(
                [
                    e,
                    p,
                    len(a),
                    sum(int(r["B"]) for r in a),
                    sum(float(r["cpu_s"]) for r in group),
                    sum(int(r["cells"]) for r in group),
                    sum(r["lo"] >= 0.8 for r in a),
                    min(r["lo"] for r in a),
                ]
            )
