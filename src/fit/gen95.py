import os
from pathlib import Path
import importlib.metadata as md, multiprocessing as mp, sys, time, hashlib
import json, numpy as np, opendp.prelude as dp
from settings93 import base, keys, scales

assert md.version("opendp") == "0.16.0"
dp.enable_features("contrib")
n = 4096
b = 128
arms = ["1000", "1250", "1500", "1750", "globalnull", "groupnull"]
out = Path("draw")
out.mkdir(exist_ok=True)


def go(job):
    key, arm = job
    now = time.monotonic()
    target = out / (key + "-" + arm + ".npy")
    meta = target.with_suffix(".json")
    if meta.exists():
        assert (
            hashlib.sha256(target.read_bytes()).hexdigest()
            == json.loads(meta.read_text())["sha256"]
        )
        return
    m = base(key)
    shape = (n, b, len(m))
    seed = 9503411 + keys.index(key)
    if arm == "mask":
        vals = np.random.default_rng(seed).binomial(128, 0.5, size=shape).astype(np.uint8)
    else:
        vals = np.empty(shape, np.int32)
        s = scales(key, arm)
        for si in sorted(set(s)):
            idx = np.where(s == si)[0]
            mech = dp.m.make_laplace(
                dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(si)
            )
            for st in range(0, n, 64):
                v = np.asarray(mech([0] * (64 * b * len(idx))), dtype=np.int64)
                assert np.max(np.abs(v)) < 2**31
                vals[st : st + 64, :, idx] = v.reshape(64, b, -1)
    np.save(target, vals)
    rec = {
        "key": key,
        "arm": arm,
        "shape": shape,
        "mask_seed": seed,
        "opendp": md.version("opendp"),
        "sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
    }
    meta.write_text(json.dumps(rec) + "\n")
    print(key, arm, round(time.monotonic() - now, 2), flush=True)


if __name__ == "__main__":
    jobs = [
        (key, arm)
        for arm in ["mask", "1500", "1000", "globalnull", "groupnull", "1250", "1750"]
        for key in keys
    ]
    with mp.Pool(min(6, int(os.environ.get("JOBS", "1")))) as pool:
        list(pool.imap_unordered(go, jobs))
    print("All paired fresh report blocks generated.", flush=True)
