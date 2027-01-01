"""Report B80, reservation diagnostics and six-call contrasts from held-out audits."""

from exp import *

f = read("frozen.json")
tgt = read("targets.json")
assert read("meta.json")["N"] == N
for fn, h in read("meta.json")["file_hash"].items():
    assert sha(fn) == h
fields = {}
dat = {}
hh = set()
for key in tgt:
    for arm in (1, 2):
        stem = "held/%s_s%s" % (key, arm)
        r = read(stem + ".json")
        assert r["N"] == N and r["arm"] == arm and r["key"] == key
        assert r["hash"] not in hh
        hh.add(r["hash"])
        power = np.array(r["curve"])
        with np.load(stem + ".npz") as z:
            means = z["v"]
        assert means.shape == (N, power.shape[1]) and power.shape[0] == H
        assert (
            np.allclose(means.mean(0), power[5])
            and 0 <= means.min() <= means.max() <= 1
        )
        for j in range(power.shape[1]):
            fields[key, arm, j] = power[:, j]
            dat[key, arm, j] = means[:, j]


def first(v):
    return next((i + 1 for i, p in enumerate(v) if p >= target), H + 1)


def CI(p):
    return [limit(p, N, 2 * H * len(fields), a) for a in [False, True]]


def band(curve):
    lo, hi = np.array([CI(s) for s in curve]).T
    return first(curve), first(hi), first(lo)


def pct(p):
    return "%.3f" % (100 * p)


def F(ci):
    return "[" + ",".join(map(pct, ci)) + "]"


records = {}
for k, arm, j in fields:
    if arm != 1:
        continue
    a = fields[k, arm, j]
    c = fields[k, 2, j]
    print(
        k,
        (["PG", "AD", "pooled"][j]),
        "P6",
        pct(a[5]),
        F(CI(a[5])),
        "F6",
        pct(c[5]),
        F(CI(c[5])),
        "B80",
        band(a),
        "P5,9,10",
        F(a[[4, 8, 9]]),
    )
for op in ops:
    print("primary", op)
    for j, name in enumerate(names):
        b, _, w, k, p, ll = f[op][name]
        a = fields[k, 1, j]
        c = fields[k, 2, j]
        print(
            name,
            k,
            "reserve",
            b,
            "P",
            pct(a[b - 1]),
            "F",
            pct(c[b - 1]),
            "B80",
            band(a),
            "P6",
            pct(a[5]),
            "F6",
            pct(c[5]),
        )
        records[op + name] = dict(
            key=k, reserved=b, pp=a[b - 1], ff=c[b - 1], b80=band(a), p6=a[5], f6=c[5]
        )


def diff(k, i, h, j):
    a = dat[k, 1, i]
    b = dat[h, 1, j]
    se = (
        (a - b).std(ddof=1) / np.sqrt(N)
        if k == h
        else np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / N)
    )
    w = t.isf(0.05 / 2 / 8, N - 1) * se
    d = (a - b).mean()
    print("gap", k, i, h, j, pct(d), F([d - w, d + w]))


for op in ops:
    diff(f[op][names[0]][3], 0, f[op][names[1]][3], 1)
diff("count_6_0", 0, "count_6_0", 1)
diff("count_6_0", 0, "count_1_0", 0)
diff("distinct_6_0", 0, "distinct_6_3", 2)
diff("distinct_6_3", 0, "distinct_6_3", 2)
diff("having_2_0", 0, "having_6_0", 0)
if not Path("results.json").exists():
    save("results.json", records)
else:
    assert records == read("results.json")
