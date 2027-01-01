"""Compare group choices at each fixed budget."""

from pathlib import Path
from fractions import Fraction
import sys, csv, json
import numpy as np


dest = Path(sys.argv[1])
task = sys.argv[2]
if task == "select":
    with (dest / "group-pilot.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["corrected"] == "0"]
    chosen = []
    for key, method in sorted({(r["key"], r["method"]) for r in rows}):
        candidates = [r for r in rows if (r["key"], r["method"]) == (key, method)]
        pick = min(candidates, key=lambda r: (-float(r["conservative"]), int(r["G"])))
        chosen.append([key, method, int(pick["G"])])
    with (dest / "frozen-groups.json").open("x") as f:
        json.dump(chosen, f)
elif task == "report":
    choices = json.loads((dest / "frozen-groups.json").read_text())
    with (dest / "groups.csv").open() as f:
        rows = list(csv.DictReader(f))
    with (dest / "group-selected.csv").open("x") as out:
        w = csv.writer(out)
        w.writerow(
            ["key", "method", "corrected", "blocks", "chosen_G", "chosen_rate", "all_G", "all_rate"]
        )
        for key, method, g in choices:
            for arm in ["0", "1"]:
                z = {
                    int(r["G"]): r
                    for r in rows
                    if (r["key"], r["method"], r["corrected"]) == (key, method, arm)
                }
                w.writerow(
                    [
                        key,
                        method,
                        arm,
                        z[g]["blocks"],
                        g,
                        z[g]["conservative"],
                        max(z),
                        z[max(z)]["conservative"],
                    ]
                )
else:
    raise ValueError(task)
