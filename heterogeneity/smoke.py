"""Exercise each branch on fresh outputs, without estimating any study endpoint."""
import numpy as np

import checkctrl
import compare
import sales
import supply
from native_service import Design, G, seed


def exercise(query, evaluate, columns, levels):
    for factor in (1, 2):
        rng = np.random.default_rng(seed("smoke" + query.name + str(factor)))
        x = rng.integers(0, 2, (8, 16, G, query.k), dtype=np.uint8)
        y = query.release(x @ (1 << np.arange(query.k)), factor)
        r = evaluate(x, y, 50)
        assert r.shape == (8, 16, columns)
        assert np.allclose(evaluate(x[:4, :6], y[:4, :6], 50)[:, -1], r[:4, 5], atol=1e-9)
        if levels and factor == 1:
            for matrix in compare.invert(evaluate, x, y, 4, r):
                assert matrix.shape == (4, columns) and np.isfinite(matrix).all()
    query.db.close()


for ds in supply.KEYS:
    exercise(Design(ds + "_distinct"), lambda x, y, h: compare.paired_scores(x, y, h, 1), 5, False)
    for k in [2, 3, 6]:
        checkctrl.check(f"{ds}-{k}", 8)
    for k in [1, 3, 4, 12]:
        q = supply.Supply(ds, k)
        exercise(q, supply.scorer(q, 1), 2, k == 3)
    print("Verified five scores, independent controls and identifier supply on", ds)
for menu in ["001", "222", "006"]:
    q = sales.Sales(menu)
    evaluate = sales.scorer(q, 1)
    assert len(sales.pilot(menu, q, 1, evaluate, n=8)) == 4
    exercise(q, evaluate, 4, False)
print("Verified price menus, public pilots and both OpenDP arms.")
print("Smoke checks passed.")
