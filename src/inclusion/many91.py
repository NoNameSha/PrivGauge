"""Constructive lower bound for 128 independent fair candidates."""

from exact91 import *

chain = c.CDLL("./chain91.so")
chain.grid91.argtypes = [c.c_void_p] * 3
chain.grid91.restype = c.c_int
K = 128
prior = [math.comb(K, j) for j in range(K + 1)]


def caps():
    # Relax privacy slightly, then upper-round each private cap.
    a = 60653
    b = 100000
    assert a * V < b * expneg(2)[0]
    tent = [a**d * b ** (K - d) for d in range(K + 1)]
    arr = np.zeros((K + 2, K + 2), np.int64)
    for v in range(K + 1):
        F = [0]
        for j, p in enumerate(prior):
            F.append(F[-1] + p * tent[abs(j - v)])
        for l in range(v + 1):
            for h in range(v + 1, K + 2):
                arr[l, h] = max(int(arr[l, h]), ceil(D * (F[h] - F[l]), F[-1]))
    assert (
        arr[0, K + 1] == D
        and np.all(np.diff(arr, axis=1) >= 0)
        and np.all(np.diff(arr, axis=0) <= 0)
    )
    return arr


def cdf(d):
    # P(noise < d)
    t = d if d > 0 else 1 - d
    l = low[t] * V // (V + rh)
    h = ceil(high[t] * V, V + rl)
    if d > 0:
        return V - h, V - l
    return l, h


def masses(cap, N=4):
    centers = [(cap - 128 + j) ** 2 for j in range(K + 1)]
    # cuts from consecutive answers at quartiles. Round each cut down.
    cuts = [centers[j] + (centers[j + 1] - centers[j]) * a // N for j in range(K) for a in range(N)]
    cuts.append(centers[-1])
    assert len(cuts) == N * K + 1 and len(cuts) == len(set(cuts))
    arr = np.empty((len(cuts) + 1, K + 1), np.int64)
    for j, v in enumerate(centers):
        c0 = d0 = 0
        coef = D * prior[j]
        den = V * (2**K)
        for i, t in enumerate(cuts + [None]):
            c1, d1 = (V, V) if t == None else cdf(t - v)
            l = max(0, coef * (c1 - d0) // den)
            h = coef * (d1 - c0) // den
            assert l == h
            arr[i, j] = l
            c0, d0 = c1, d1
    assert D - arr.size < arr.sum() <= D
    return arr


# Edges: eighths, then bisect the last eighth through 255/256.
grid = [D * i // 8 for i in range(8)] + [D - D // (2**j) for j in range(4, 9)] + [D]
width = list(map(int, np.diff(grid)))


def logweight(p, q):
    # Nearest integer on the 17/16 log grid. Check by rational comparisons.
    r = F(p, q)
    w = round(math.log(float(r), 17 / 16))
    assert F(17, 16) ** (2 * w - 1) < r * r < F(17, 16) ** (2 * w + 1)
    return w


def marginal(cap, tent, N):
    M = masses(cap, N)
    # Each rounded-down model mass is assigned in the corresponding cap interval.
    # Use lower rational sums for the probability of each rank bin.
    out = np.empty((K + 2, 2), np.int64)
    T = [0] * len(width)
    for row in M:
        if row.sum() == 0:
            continue
        count = chain.grid91(tent.ctypes.data, row.ctypes.data, out.ctypes.data)
        q0, p0 = 0, 0
        assert tuple(out[count - 1]) == (D, row.sum())
        for i in range(1, count):
            q, p = map(int, out[i])
            assert q0 < q and p0 <= p
            if p > p0:
                for l, (a, b) in enumerate(zip(grid, grid[1:])):
                    overlap = min(q, b) - max(q0, a)
                    if overlap > 0:
                        T[l] += (p - p0) * overlap // (q - q0)
            q0, p0 = q, p
    assert D - 200000 < sum(T) <= D and min(T) > 0
    w = [logweight(p, q) for p, q in zip(T, width)]
    for j in range(1, len(w)):
        w[j] = min(w[j - 1], w[j])
    return list(map(int, T)), [v - w[-1] for v in w]


def many(N=4):
    Q = caps()
    call = [D]
    alt = [D]
    certificate = []
    for cap in m:
        P, W = marginal(cap, Q, N)
        ref = [0] * (1 + max(W))
        real = [0] * len(ref)
        for p, q, w in zip(P, width, W):
            ref[w] += q
            real[w] += p
        call = conv(call, ref, 1)
        alt = conv(alt, real, 0)
        certificate.append(dict(cap=cap, prob=P, weight=W))
    print("weights", [t["weight"][0] for t in certificate])
    print("one call masses", int(call.sum()), int(alt.sum()))
    T = U = [D]
    for i in range(6):
        T = conv(T, call, 1)
        U = conv(U, alt, 0)
    assert int(T.sum()) >= D and int(U.sum()) <= D
    j = next(i for i in range(len(T)) if int(T[i:].sum()) * 20 <= D)
    print(
        "six",
        len(T),
        "cut",
        j,
        "upper size",
        int(T[j:].sum()),
        "lower power",
        int(U[j:].sum()),
        "previous",
        int(T[j - 1 :].sum()),
        "D",
        D,
        flush=True,
    )
    assert int(U[j:].sum()) * 100 > D * 80
    data = dict(
        denominator=D,
        profiles=certificate,
        grid=grid,
        threshold=j,
        size_upper=int(T[j:].sum()),
        power_lower=int(U[j:].sum()),
    )
    Path("many-certificate.json").write_text(json.dumps(data, indent=1) + "\n")


if __name__ == "__main__":
    many()
