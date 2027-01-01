import json
import os
from collections import Counter
from multiprocessing import get_context
from pathlib import Path

from plans import freeze, names, pilot

fixed = {}
tasks = [(128, p, 6, rep) for rep in range(1, 13) for p in range(65)]
for rep in range(1, 13):
    fixed[rep] = {}


def go(t):
    k, p, a, d = pilot(t)
    return t[-1], k, p, a


with (
    get_context("fork").Pool(min(14, int(os.getenv("JOBS", "4")))) as ex,
    open("repeats.tsv", "x") as out,
):
    for rep, k, p, a in ex.imap_unordered(go, tasks):
        fixed[rep][k, p] = a
        print(rep, k, p, *a.flatten(), file=out, flush=True)
        if len(fixed[rep]) == 65:
            series = freeze(fixed[rep], 65)
            print(rep, [(r["p"], r["B"], r["tied"]) for r in series], flush=True)
for j in range(2):
    print(
        names[j],
        Counter((freeze(z, 65)[j]["B"], freeze(z, 65)[j]["p"]) for z in fixed.values()),
    )
Path("repeats.json").write_text(
    json.dumps([freeze(z, 65) for z in fixed.values()], indent=1)
)
