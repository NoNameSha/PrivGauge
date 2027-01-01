"""Evaluate frozen and diagnostic inputs with fresh DuckDB and OpenDP calls."""

from exp import *


def run(key, arm):
    start = time.time()
    assert key in read("targets.json")
    q = qbuild(key)
    totals = None
    vals = []
    h = hashlib.sha256()
    profile = split(key)[2]
    b = H
    for part in range(N // 2048):
        x, y = records(q, part, arm, 2048, b, False)
        h.update(x.tobytes())
        h.update(y.tobytes())
        tag = "live-%s-%s" % (arm, part)
        if profile:
            s = scores.evaluate(q.grid, True, E, 1.0, seed(q.name, tag), y - q.base, x)[
                :, :, [0, 3, 2]
            ]
        else:
            s = score(q, x, y, tag)
        assert s.shape[:2] == (2048, b)
        sums = s.sum(0)
        totals = sums if totals is None else totals + sums
        vals.append(s[:, 5, :])

    q.db.close()
    v = np.vstack(vals)
    assert v.shape[0] == N and np.allclose(totals[5] / N, v.mean(0))
    fname = f"held/{key}_s{arm}"
    np.savez_compressed(fname + ".npz", v=v)
    save(
        fname + ".json",
        dict(
            key=key,
            arm=arm,
            N=N,
            curve=(totals / N).tolist(),
            hash=h.hexdigest(),
            seconds=time.time() - start,
        ),
    )
    print(
        "tested",
        key,
        arm,
        "six",
        v.mean(0),
        "time",
        round(time.time() - start, 1),
        flush=True,
    )


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]))
