"""Exercise the two input designs without producing trial summaries."""
import numpy as np

from native_service import Design, G, tasks
from dpa import invert, table
from multi import score


def smoke():
    rng = np.random.default_rng(19043)
    for name in tasks:
        query = Design(name)
        n, budget = 8, 16
        pair = name.endswith("_distinct")
        for factor in (1, 2):
            a, b = query.pair_data(n, 18, factor)
            assert a.shape == b.shape == (n, 9)
            votes = table(6, query.d)
            curves = invert(3, query.d, a[:, 2], b[:, 2])
            for label in votes:
                assert curves[label].shape == (55, n)
                assert np.allclose(votes[label][a[:, 2], b[:, 2]], curves[label][24])
            for k in ([3, 6] if pair else [12]):
                bits = rng.integers(0, 2, (n, budget, G, k), dtype=np.uint8)
                pos = np.arange(k) * (2 if k == 3 else 1)
                reports = query.release(bits @ (1 << pos), factor)
                rates = score(query, bits, reports, 50, "smoke", k == 6)
                assert rates.shape == (n, budget, 3 if k == 6 else 2)
        query.db.close()
        print(name, "checked")
    print("Smoke check complete")


if __name__ == "__main__":
    smoke()
