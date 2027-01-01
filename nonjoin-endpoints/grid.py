"""Generate the Weighted Nested and pooled grids for three repeat buyers."""
from functools import lru_cache
from itertools import product
from math import comb, prod
import os
from pathlib import Path

import numpy as np
from weighted import Pricer


@lru_cache(maxsize=55)
def contents(h):
    states = list(product(range(3), repeat=3))
    mult = [prod(comb(2, i) for i in state) for state in states]
    centers = np.asarray([sum(i > 0 for i in state) for state in states])
    totals = [sum(state) for state in states]
    lines = ["3 2 2 2"]
    lines.extend(f"{c} {j} {n}" for c, j, n in zip(centers, totals, mult))
    for pooled in (False, True):
        if pooled:
            solver = Pricer([6], [(i,) for i in range(7)],
                            [comb(6, i) for i in range(7)], h / 100)
        else:
            solver = Pricer([2, 2, 2], states, mult, h / 100)
        lines.append("4")
        for center in np.linspace(0, 3, 4):
            mass = np.asarray(mult) * np.exp(-np.abs(centers - center))
            if pooled:
                mass = np.bincount(totals, weights=mass, minlength=7)
            layers = list(solver.layers(mass / mass.sum(), 6))
            lines.append(str(len(layers)))
            lines.extend(" ".join(map(str, (score, cap, *inc))) for score, cap, inc in layers)
    return ("\n".join(lines) + "\n") * 8


def paired_grid(h):
    # evaluate_grid reads this table synchronously. Each worker owns a single
    # scratch file, and shares the computed layers across its two service arms.
    target = Path(os.environ["TMPDIR"]) / f"paired-{os.getpid()}.grid"
    target.write_text(contents(h))
    return target
