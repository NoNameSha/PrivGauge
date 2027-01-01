from exp import *
from scipy.special import kl_div

s = read("sensitivity.json")
keys = sorted(read("menu.json"))
locked = read("frozen.json")
for op in ops + ["distinct6"]:
    opts = [
        k
        for k in keys
        if k.startswith(op + "_") or (op == "distinct6" and k.startswith("distinct_6_"))
    ]
    for name, j in zip(names, range(2)):
        for i in range(13):
            pool = []
            for key in opts:
                ps = (
                    read("pilot/" + key + ".json")
                    if i == 0
                    else read("sensitivity/" + key + ".json")[i - 1]
                )
                for b, vals in enumerate(ps, 1):
                    p = vals[j]
                    if p >= 0.80 and P * (
                        kl_div(p, 0.8) + kl_div(1 - p, 0.2)
                    ) >= np.log(2 * len(opts) * H / 0.05):
                        pool.append([b, split(key)[1], key])
            sel = min(pool)
            assert sel == (
                [locked[op][name][h] for h in (0, 2, 3)]
                if i == 0
                else s[op][name][i - 1]
            )
print("13 searches x 2 methods x 4 menus validated")
assert Path("frozen.json").stat().st_mtime_ns < min(
    p.stat().st_mtime_ns for p in Path("held").iterdir()
)
for k in read("targets.json"):
    for arm in [1, 2]:
        pre = "held/" + k + "_s" + str(arm)
        d = np.array(read(pre + ".json")["curve"])
        with np.load(pre + ".npz") as z:
            assert np.allclose(z["v"].mean(0), d[5], atol=1e-11, rtol=0)
            if k == "having_2_0":
                print(
                    "having two max diff in means", arm, np.max(abs(d[:, 0] - d[:, 1]))
                )
for op in ops:
    for j, name in enumerate(names):
        r = read("results.json")[op + name]
        k = r["key"]
        a = read("held/" + k + "_s1.json")["curve"]
        c = read("held/" + k + "_s2.json")["curve"]
        assert next(b + 1 for b, v in enumerate(a) if v[j] >= 0.80) == r["b80"][0]
        assert r["p6"] == a[5][j] and r["f6"] == c[5][j]
        print(
            op,
            name,
            "P6/F6 %.2f %.2f" % (r["p6"] * 100, r["f6"] * 100),
            "B80",
            r["b80"],
            "reserved",
            r["reserved"],
        )
print("holdouts and curve verified")
