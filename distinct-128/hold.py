import hashlib
import json
import os
import subprocess
import time
from multiprocessing import get_context
from pathlib import Path

import duckdb
import numpy as np
from native_service import measure

from plans import G, H, L, N, answers, run, seed, select


def scorehold(job):
    k, p, arm, sub = job
    st = time.time()
    T = 4
    S = 512
    E = L.build128(k, p)
    with duckdb.connect(
        config={
            "threads": 1,
            "temp_directory": os.environ["TMPDIR"],
            "memory_limit": "2048MB",
            "preserve_insertion_order": False,
        }
    ) as db:
        groups = select(k, p)
        u = np.asarray([[v for r, v in a + b] for a, b in groups], dtype=np.int64)
        assert u.shape == (G, k + 10)
        h = hashlib.sha256()
        h.update(json.dumps(groups).encode())
        slices = []
        for seg in range(sub, N // S, T):
            rng = np.random.default_rng(seed("held", k, p, arm, seg))
            x = rng.integers(0, 2, (S, H, G, k), dtype=np.uint8)
            expect = answers(x, p)
            observed = np.empty((S * H, G), dtype=np.int64)
            for i0 in range(0, S * H, 512):
                xx = x.reshape(-1, G, k)[i0 : i0 + 512]
                mask = np.ones((len(xx), G, k + 10), dtype=bool)
                mask[..., 10:] = xx
                # Materialize only the submitted customer identifiers from each real SKU,
                # with a different SQL group for each (call,sku) and no unsubmitted rows.
                cid = np.broadcast_to(u, mask.shape)[mask]
                gid = np.repeat(
                    np.arange(len(xx) * G, dtype=np.int32), mask.sum(-1).ravel()
                )
                db.register("submitted", {"sku_call": gid, "buyer": cid})
                q = db.execute(
                    "select sku_call, count(distinct buyer) as val from submitted group by sku_call order by sku_call"
                ).fetchnumpy()
                assert np.array_equal(q["sku_call"], np.arange(len(xx) * G))
                observed[i0 : i0 + len(xx)] = q["val"].reshape(-1, G)
                db.unregister("submitted")
            obs = observed.reshape(S, H, G)
            assert np.array_equal(obs, expect + 10)
            y = measure(obs, arm) - 10
            res = run(E, x, y, seed("test", k, p, arm, seg))
            h.update(x.tobytes())
            h.update(y.tobytes())
            slices.append(res)
    L.release128(E)
    r = np.concatenate(slices)
    assert len(r) == N // T
    return k, p, arm, sub, r.sum(0), r[:, 5, :].copy(), h.hexdigest(), time.time() - st


def evaluate():
    lock = json.loads(Path("locked.json").read_text())
    jobs = [
        (k, p, arm, sub)
        for sub in range(4)
        for k, p in lock["targets"]
        for arm in (1, 2)
    ]
    results = {}
    with get_context("fork").Pool(
        min(int(os.getenv("JOBS", "4")), len(jobs))
    ) as workers:
        for k, p, arm, sub, s, r, h, d in workers.imap_unordered(scorehold, jobs):
            print("finished", k, p, arm, sub, round(d, 2), flush=True)
            results[k, p, arm, sub] = s, r, h
    digests = set()
    for k, p in lock["targets"]:
        for arm in [1, 2]:
            ac = [results[k, p, arm, j] for j in range(4)]
            rates = sum(u[0] for u in ac) / N
            r = np.concatenate([u[1] for u in ac])
            assert len(r) == N
            assert np.allclose(rates[5], r.mean(0))
            for _, _, h in ac:
                assert h not in digests
                digests.add(h)
            dest = "held-%s-%s-%s" % (k, p, arm)
            np.savez_compressed(
                dest + ".npz", r=r, curve=rates, hashes=[u[2] for u in ac]
            )
            print("tested", k, p, arm, "six", rates[5], flush=True)


if __name__ == "__main__":
    subprocess.run(["sha256sum", "--quiet", "-c", "frozen.sha"], check=True)
    evaluate()
    subprocess.run(["sha256sum", "--quiet", "-c", "frozen.sha"], check=True)
