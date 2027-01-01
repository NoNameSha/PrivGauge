import os

"""Public pair controls. Native SQL and batched release-noise study are reported separately."""
import numpy as np, time, csv, sys
from pathlib import Path
from pair import Endpoint, TASKS
from adapters import Streams, PairTest, seed_stat, test_statistics, hit
from common import nested
from scipy.special import expit
from scipy.stats import binom
from os import environ

datadir = Path(os.environ["CATALOGUE"])


def main(tag, task, lo, n, kind):
    assert kind == "batch"
    batched = kind == "batch"
    arms = [Endpoint(task, datadir, ctrl) for ctrl in (False, True)]
    profile = arms[0].profile
    assert profile == arms[1].profile
    _, c0, c1, eps, alpha, scale = profile
    budgets = [256, 1024, 4096, 16384, 64000] if batched else [256]
    print(tag, task, n, kind, profile, flush=True)
    start = time.perf_counter()
    tests = {
        b: {
            m: PairTest(profile, m, b)
            for m in (
                ["StatDP", "DP-Sniper", "DP-Sniper.01", "Histogram"]
                if batched
                else ["StatDP", "DP-Sniper", "DP-Sniper.01"]
            )
        }
        for b in budgets
    }
    with open(f"{tag}-{task}-{lo}.csv", "x") as f:
        fd = csv.writer(f)
        fd.writerow(["trial", "task", "arm", "B", "method", "value"])
        for i in range(lo, lo + n):
            seed = 890000000 + TASKS.index(task) * 100000 + i + int(batched) * 5000000
            bits = np.random.default_rng(seed).integers(0, 2, max(budgets), dtype=np.int8)
            for arm in (i % 2, 1 - i % 2):
                service = arms[arm]

                def draw(a, n):
                    return np.array(service.execute(a, n))

                B = max(budgets)
                N = 5 * B // 8
                pools = [draw(a, N) for a in (0, 1)]
                x = bits
                vv = Streams(pools)
                yy = vv.masked(x)
                assert sum(vv.used) == B
                _, det = nested(
                    np.array([[c0, c1]], float),
                    yy.reshape(1, B, 1),
                    x.reshape(1, B, 1),
                    s=scale,
                    e=eps,
                    a=alpha,
                )
                for b in budgets:

                    def add(m, v):
                        fd.writerow([i, task, arm, b, m, float(v)])

                    h = b // 2
                    for key, obj in tests[b].items():
                        pool = Streams(pools)
                        if key == "StatDP":
                            seed_stat(seed + b * 10000)
                        v = obj.run(pool, np.random.default_rng(seed))
                        assert sum(pool.used) == b
                        add(key, v)
                    t = (c0 + c1 + eps * scale) / 2
                    cnt = [int((p[:h] > t).sum()) for p in pools]
                    seed_stat(seed + b * 10000 + 499)
                    add("StatDP-fixed", test_statistics(max(cnt), min(cnt), eps, h) <= alpha)
                    x = bits[:b]
                    st = Streams(pools)
                    y = st.masked(x)
                    assert sum(st.used) == b
                    add("Endpoint", hit(y, x, c0, c1, eps, alpha, False))
                    add("Midpoint", hit(y, x, c0, c1, eps, alpha, True))
                    assert np.array_equal(y, yy[:b])
                    add("Nested", det[0, b - 1])
            if (i - lo + 1) % 2 == 0 or i == lo + n - 1:
                print(i, round(time.perf_counter() - start, 3), flush=True)
                f.flush()


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
