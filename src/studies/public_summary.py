from common import *
import json


def scoretab(f):
    info = json.loads(f.with_suffix(".json").read_text())
    n, b, g = info["N"], info["B"], info["G"]
    vv = np.fromfile(f, dtype=np.float64).reshape(n, b, 7)
    assert (vv[:, 16:, 2:4] == -1).all()
    nsel, nhit, nmid = (vv[:, :, i].astype(int) for i in (4, 5, 6))
    q = expit(0.5)
    lookup = np.arange(b * g + 1)
    cut = binom.isf(0.05, lookup, q)
    tail = binom.sf(cut, lookup, q)
    coin = (0.05 - tail) / binom.pmf(cut, lookup, q)
    assert coin.min() >= 0 and coin.max() <= 1
    row = np.arange(1, b + 1) * g
    rules = dict(
        Nested1=vv[:, :, 0],
        Nested1_no_coin=vv[:, :, 1],
        Nested128=vv[:, :16, 2],
        Nested128_no_coin=vv[:, :16, 3],
        Endpoints=(nhit > cut[nsel]).astype(float),
        Endpoints_coin=(nhit > cut[nsel]) + coin[nsel] * (nhit == cut[nsel]),
        Midpoint=(nmid > cut[row]).astype(float),
        Midpoint_coin=(nmid > cut[row]) + coin[row] * (nmid == cut[row]),
    )
    return info, rules


files = sorted(Path("public").glob("*.scores"))
assert len(files) == 6
# Simultaneous family over all reported public rate cells and all paired power differences.
nf = 0
for f in files:
    info, d = scoretab(f)
    nf += sum(r.shape[1] for r in d.values()) + (4 * 16 if not info["arm"] else 0)
ext = pd.read_csv("extension_rates.csv")
nf += len(ext)
assert (ext.family == nf).all()
rates_list = []
contrasts = []
cross = []


def first(t, k):
    rows = [r["B"] for r in t if r[k] >= 80.0]
    return rows[0] if rows else np.inf


for f in files:
    info, d = scoretab(f)
    label = {k: info[k] for k in ("key", "G", "N", "arm")}
    for name, r in d.items():
        assert np.isfinite(r).all() and 0 <= r.min() <= r.max() <= 1
        items = []
        for i, x in enumerate(r.T, 1):
            p, l, h = (cp if "no_coin" in name or name in ["Endpoints", "Midpoint"] else rates)(
                x, nf
            )
            items.append(dict(**label, method=name, B=i, pct=p, lo=l, hi=h, family=nf))
        if info["key"] == "Click_date" and name == "Nested1":
            items.extend(ext[ext.arm == info["arm"]].to_dict("records"))
        rates_list.extend(items)
        if not info["arm"]:
            cross.append(
                dict(
                    **label,
                    method=name,
                    grid_end=len(items),
                    first=first(items, "pct"),
                    earliest=first(items, "hi"),
                    latest=first(items, "lo"),
                    at6=items[5]["pct"],
                    at6_lo=items[5]["lo"],
                    at6_hi=items[5]["hi"],
                )
            )
    if not info["arm"]:
        for left, right in [
            ("Nested128", "Nested1"),
            ("Nested128_no_coin", "Nested1_no_coin"),
            ("Nested128", "Endpoints_coin"),
            ("Nested128", "Midpoint_coin"),
        ]:
            for i in range(16):
                p, l, h = gain(d[left][:, i] - d[right][:, i], nf)
                contrasts.append(
                    dict(**label, left=left, right=right, B=i + 1, pp=p, lo=l, hi=h, family=nf)
                )
assert len(rates_list) + len(contrasts) == nf
a, b, c = map(pd.DataFrame, [rates_list, contrasts, cross])
for name, df in [("rates", a), ("gains", b), ("crossings", c)]:
    df.to_csv("public_" + name + ".csv", index=False, float_format="%.10g")
rows = []
for key, v in c.groupby("key"):
    one = v.query('method=="Nested1"').iloc[0]
    many = v.query('method=="Nested128"').iloc[0]
    rows.append(
        dict(
            key=key,
            one=one["first"],
            many=many["first"],
            saving=one["first"] - many["first"],
            min_saved=one.earliest - many.latest,
            max_saved=one.latest - many.earliest,
            ratio=one["first"] / many["first"],
            percent_saved=100 * (1 - many["first"] / one["first"]),
            pct_min=100 * (1 - many.latest / one.earliest),
            pct_max=100 * (1 - many.earliest / one.latest),
            bits_single=one["first"] * one.G,
            bits_multi=many["first"] * many.G * 128,
        )
    )
saving = pd.DataFrame(rows)
saving.to_csv("public_savings.csv", index=False)
print("family", nf)
print(c.round(3).to_string(index=False))
print(b.query('left=="Nested128" and right=="Nested1" and B==6').round(4).to_string(index=False))
print(saving.round(3).to_string(index=False))
print(
    a.query('arm==1 and B==6 and method in ["Nested128","Nested1"]').round(4).to_string(index=False)
)
print("largest control lower limit", a.query("arm==1").lo.max())
