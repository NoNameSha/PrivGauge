from pathlib import Path
import numpy as np, math, ctypes as ct, time, json, os
from scipy.optimize import brentq

lib = ct.CDLL(str(Path("conservative.so").resolve()))
foo = lib.score_model
foo.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 4
foo.restype = None
M = 32768
batch = 128
summary = []
print("numpy version", np.__version__, "threads", os.getenv("OMP_NUM_THREADS"))
for k, N in [(1, 416), (4, 208), (16, 128)]:
    st = time.time()
    from fractions import Fraction as F

    arr = np.zeros((k + 2, k + 2), dtype=float)
    lib.get_caps(ct.c_int(k), ct.c_void_p(arr.ctypes.data))
    rlo = sum(F((-1) ** j, math.factorial(j)) for j in range(36))
    rhi = rlo + F(1, math.factorial(36))
    lo = [[math.comb(k, i) * rlo ** abs(i - v) for i in range(k + 1)] for v in range(k + 1)]
    hi = [[math.comb(k, i) * rhi ** abs(i - v) for i in range(k + 1)] for v in range(k + 1)]
    pad = []
    for l in range(k + 1):
        for u in range(l, k + 1):
            if l == 0 and u == k:
                continue
            bound = max(sum(hi[v][l : u + 1]) / sum(lo[v]) for v in range(l, u + 1))
            pad.append(float(F(float(arr[l, u + 1])) - bound))
    print("minimum prefix padding", k, min(pad), flush=True)
    assert min(pad) > 2.0e-12

    counts = np.random.default_rng(99124000 + k)
    noises = np.random.default_rng(99125000 + k)
    p = np.zeros(M)
    ref = np.zeros(M)
    for i in range(0, M, batch):
        x = np.ascontiguousarray(counts.binomial(k, 0.5, (batch, N)), dtype=np.int32)
        y = 8.0 + (16 - k + x) * (151.0 / 102.0) + noises.laplace(size=(batch, N))
        assert y.flags.c_contiguous and y.dtype == np.float64
        foo(batch, k, N, y.ctypes.data, x.ctypes.data, p[i:].ctypes.data, ref[i:].ctypes.data)
        if i % (batch * 64) == 0:
            print(k, i, time.time() - st, flush=True)
    assert (
        p.min() >= 0
        and p.max() <= 1
        and np.max(ref) <= 0.01 + 1.0e-15
        and np.min(ref) > 0.0099999999
    )
    np.savez("con-k%d.npz" % k, integrated=p, size=ref)
    a = math.fsum(p) / M
    fn = lambda x: M * (a * math.log(a / x) + (1 - a) * math.log((1 - a) / (1 - x))) - math.log(300)
    lo = brentq(fn, 0.1, a)
    print(
        "k",
        k,
        "N",
        N,
        "mean",
        a,
        "lower",
        lo,
        "seconds",
        time.time() - st,
        "size error",
        np.max(np.abs(ref - 0.01)),
        flush=True,
    )
    summary.append([k, N, a, lo])
with open("con-summary.json", "w") as f:
    json.dump(summary, f)
