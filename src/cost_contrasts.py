"""Exploratory simultaneous score contrasts on the fixed follow-up grid."""

from pathlib import Path
import numpy as np
from summarize import paired
import csv, json, sys

base = Path(sys.argv[1])
frozen = json.loads((base / "frozen.json").read_text())
grids = {"Beijing": range(8, 21), "Click": range(20, 49, 2), "Retail": range(40, 145, 8)}
family = 4 * sum(len(h) for h in grids.values())
with (base / "cost-gains.csv").open("x") as stream:
    table = csv.writer(stream)
    table.writerow(["dataset", "allocation", "B", "comparator", "gain_pp", "lo_pp", "hi_pp"])
    for name, hs in grids.items():
        for alloc in ("S2", "Chosen"):
            z = {}
            masks = None
            for test in ("Adaptive", "Nested", "WN"):
                key = "S2" if alloc == "S2" else frozen[name][test]
                with np.load(base / f"validation-{name}-{key}-1.npz") as record:
                    z[test] = record[test]
                    if masks is None:
                        masks = record["masks"]
                    else:
                        assert np.array_equal(masks, record["masks"])
                    assert z[test].shape == (4096, len(hs))
            for j, b in enumerate(hs):
                for method in ("Adaptive", "Nested"):
                    intervals = paired(z["WN"][:, j] - z[method][:, j], family)
                    table.writerow([name, alloc, b, method, *[100 * v for v in intervals]])
