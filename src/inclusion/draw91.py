"""Draw matched masks and noise for the fixed-budget inclusion comparison."""

from pathlib import Path
import numpy as np, importlib.metadata as md
import os, sys, time, json, hashlib
import opendp.prelude as dp

dp.enable_features("contrib")
from numpy.lib.format import open_memmap

D = json.loads(Path("catalog.json").read_text())
assert md.version("opendp") == "0.16.0"
N = 8192
B = 128


def mech(s):
    return dp.m.make_laplace(
        dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(s)
    )


def commit(f):
    sha = hashlib.sha256()
    with f.open("rb") as g:
        while part := g.read(2**21):
            sha.update(part)
    return sha.hexdigest()


key = sys.argv[1]
assert key in D
caps = np.array(D[key]["capacities"], np.int64)
M = int(max(caps))
G = len(caps)
f = Path("draws") / key
f.mkdir(parents=True, exist_ok=False)
seed = {"Retail_product": 9102411, "Beijing_station": 9102412, "Click_date": 9102413}[key]
rng = np.random.default_rng(seed)
T = time.monotonic()
info = dict(
    key=key,
    N=N,
    B=B,
    seed=seed,
    eps=0.5,
    alpha=0.05,
    capacities=list(map(int, caps)),
    opendp=md.version("opendp"),
    scales=dict(fault=2 * M, correct=2 * (2 * M - 1), local=[int(4 * x - 2) for x in caps]),
    digests={},
)


def mapped(name, dtype):
    return open_memmap(f / (name + ".npy"), mode="w+", dtype=dtype, shape=(N, B, G))


def done(v, name):
    v.flush()
    info["digests"][name] = commit(f / (name + ".npy"))
    print(name, round(time.monotonic() - T, 2), flush=True)


def release(d, n):
    v = np.asarray(d([0] * n), np.int64)
    assert v.min() > -(2**31) and v.max() < 2**31
    return v


bit = mapped("bit", np.uint8)
j = mapped("J", np.uint8)
for i in range(0, N, 64):
    shape = (64, B, G)
    x = rng.integers(0, 2, shape, dtype=np.uint8)
    bit[i : i + 64] = x
    j[i : i + 64] = x + rng.binomial(127, 0.5, shape).astype(np.uint8)
done(bit, "bit")
done(j, "J")
for arm in ("fault", "correct", "local"):
    if arm == "local" and min(caps) == max(caps):
        os.link(f / "correct.npy", f / "local.npy")
        info["digests"]["local"] = info["digests"]["correct"]
        continue
    v = mapped(arm, np.int32)
    if arm != "local":
        d = mech(info["scales"][arm])
        for i in range(0, N, 64):
            v[i : i + 64] = release(d, 64 * B * G).reshape(64, B, G)
    else:
        for g, h in enumerate(caps):
            if h == M:
                v[:, :, g] = np.load(f / "correct.npy", mmap_mode="r")[:, :, g]
            else:
                d = mech(4 * h - 2)
                for i in range(0, N, 1024):
                    v[i : i + 1024, :, g] = release(d, 1024 * B).reshape(1024, B)
    done(v, arm)
(f / "meta.json").write_text(json.dumps(info, indent=2) + "\n")
print("OK", key, time.monotonic() - T)
