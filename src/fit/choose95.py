from fit95 import *
import os, hashlib

outdir = Path("decisions")
outdir.mkdir(exist_ok=True)
lib = ct.CDLL(str(Path("libchoose95.so").resolve()))
lib.score_grid.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 6
lib.score_grid.restype = None
lib.reset_cache.argtypes = []
lib.reset_cache.restype = None
models = [str(i) for i in range(5, 26)] + ["1250", "1750", "globalnull", "groupnull"]


def true(arm):
    return {"1000": "10", "1500": "15"}.get(arm, arm)


def getname(k, a, m):
    return outdir / f"{k}.{a}.{m}.npz"


def required(k, a, m):
    chosen = np.load(path(k, a))
    flags = np.zeros_like(chosen)
    h = horizons(k, a) - 1
    if m in ("10", "15", true(a)):
        flags[:, h] = 1
    elif len(m) <= 2:
        flags[:, h] = chosen[:, h] == int(m)
    return flags


def score(k, a, m, req):
    now = time.monotonic()
    c, s = public(k)
    sc = scales(k, m) if len(m) > 2 else np.full(len(c), s * int(m) / 10.0)
    sc = np.ascontiguousarray(sc, dtype=np.float64)
    y = produce(k, a)
    x = np.ascontiguousarray(get(k, "mask"), np.uint8)
    n, B, g = y.shape
    out = np.full((n, B, 2), -1.0, float)
    lib.score_grid(
        n,
        B,
        g,
        c.ctypes.data,
        sc.ctypes.data,
        y.ctypes.data,
        x.ctypes.data,
        req.ctypes.data,
        out.ctypes.data,
    )
    ix = np.flatnonzero(req)
    v = out.reshape(-1, 2)[ix].copy()
    assert (v >= 0).all() and (v <= 1).all() and (v[:, 0] >= v[:, 1]).all()
    dest = getname(k, a, m)
    with dest.with_suffix(".part").open("wb") as file:
        np.savez(file, idx=ix.astype(np.int32), v=v)
    dest.with_suffix(".part").rename(dest)
    print(
        time.strftime("%T"), k, a, m, len(ix), "sec", round(time.monotonic() - now, 1), flush=True
    )


def task(spec):
    k, m, arms0 = spec
    lib.reset_cache()
    for a in arms0:
        if getname(k, a, m).exists():
            continue
        req = required(k, a, m)
        if not req.any():
            continue
        score(k, a, m, req)
    lib.reset_cache()


if __name__ == "__main__":
    jobs = []
    for k in keys:
        for m in ("10", "15"):
            for aa in [arms[:2], arms[2:4], arms[4:]] if k == keys[0] else [arms]:
                jobs.append((k, m, aa))
    for m in [
        "14",
        "16",
        "11",
        "9",
        "13",
        "12",
        "17",
        "18",
        "1250",
        "1750",
        "globalnull",
        "groupnull",
        "19",
        "20",
        "21",
        "8",
        "7",
        "22",
        "23",
        "24",
        "6",
        "25",
        "5",
    ]:
        for k in keys:
            jobs.append((k, m, arms))
    print("tasks", len(jobs), "cores", sys.argv[1], flush=True)
    with mp.Pool(int(sys.argv[1])) as pool:
        list(pool.imap_unordered(task, jobs, chunksize=1))
    print("All plans complete", flush=True)
