import json
from pathlib import Path

import numpy as np
import scores
from exp import limit

from onecall import bound
from plans import G, H, P, answers, seed

# Recompute the two-call pilot on the all-distinct layout independently
# of the menu winner. This check runs only after the planner is locked.
assert bound < 0.8
k, p = 128, 0
v = json.loads(Path("locked.json").read_text())["choices"]["fixed"][0]
rng = np.random.default_rng(seed(k, "pilot", p, 0))
vals = []
for part in range(P // 384):
    x = rng.integers(0, 2, (384, H, G, k), dtype=np.uint8)
    z = answers(x, p)
    m = -np.expm1(-1.0)
    y = z + rng.geometric(m, z.shape) - rng.geometric(m, z.shape)
    yy = y[:, :2, :].copy()
    xx = x[:, :2, :, :].copy()
    m0 = scores.evaluate(
        "tmp/verify_128.grid", False, 0.5, 1.0, seed("pilot", 0, k, p, part), yy, xx
    )
    vals.append(m0[:, 1, 0])
r = float(np.concatenate(vals).mean())
lo = limit(r, P, 2 * 65 * 16)
a = next(
    a for a in Path("pilot.tsv").read_text().splitlines() if a.startswith("128 0 ")
)
assert abs(r - float(a.split()[4])) < 1.0e-12
print("Two-call pilot and lower limit", r, lo, "frozen plan", v["k"], v["p"], v["B"])
if lo >= 0.8:
    # One call is ruled out and this profile comes first by layout key.
    assert (v["k"], v["p"], v["B"]) == (k, p, 2)
