"""Secondary comparison. Pick the width independently for B=6 in the pilot."""

import numpy as np, pandas as pd, json, csv
from pathlib import Path
from common import nested, gain, rates

records = []
contrasts = []
for key, ds in [
    ("Retail_product", "Retail"),
    ("Beijing_station", "Beijing"),
    ("Click_date", "Clickstream"),
]:
    root = Path("draws") / key
    m = np.array(json.loads((root / "meta.json").read_text())["capacities"], np.int64)
    g = len(m)
    pilot = pd.read_csv("pilot-" + key + ".csv")
    w = int(pilot.sort_values(["power6", "width"], ascending=[False, True]).iloc[0]["width"])
    # Any wider omitted plan cannot win at B=6 given the bound on power.
    assert (
        0.05 * np.exp(6 * g * np.logaddexp(0.0, -0.5 * (pilot.width.max() + 1)))
        < pilot.power6.max()
    )
    load = lambda t: np.load(root / (t + ".npy"), mmap_mode="r")[:, :6].astype(np.int64)
    x = load("bit")
    v = (m - w + w * x) ** 2
    saved = lambda a, b: np.load(Path("scores") / key / (a + "-" + b + ".npz"))["r"][:, 5]
    rc = []
    for a in ("fault", "correct", "local"):
        r, d = nested(
            (m[:, None] - w + w * np.arange(2)) ** 2,
            v + load(a),
            x,
            s=2 * max(m),
            e=w * 0.5,
            a=0.05,
        )
        u = r[:, -1].copy()
        if w == json.loads(Path("choices.json").read_text())[key]:
            assert np.array_equal(u, saved("tuned", a))
        rc.append(u)
        records.append([ds, w, a, *rates(u, 9)])
    for name, h in [
        ("block128", saved("block128", "fault")),
        ("target80", saved("tuned", "fault")),
        ("best6", rc[0]),
        ("scale", saved("scale", "fault")),
        ("weighted", saved("weighted", "fault")),
    ]:
        left = saved("independent", "fault")
        diff = left - h
        # simultaneous, paired, distribution-free Hoeffding bounds for differences in [-1,1]
        bnd = np.sqrt(2 * np.log(2 * 15 / 0.05) / len(diff))
        contrasts.append(
            [ds, name, *[100 * z for z in (diff.mean(), diff.mean() - bnd, diff.mean() + bnd)]]
        )
a = pd.DataFrame(
    records, columns=["dataset", "width", "arm", "estimate_pct", "lower95_pct", "upper95_pct"]
)
b = pd.DataFrame(
    contrasts, columns=["dataset", "comparator", "gain_pp", "lower95_pp", "upper95_pp"]
)
print(a.round(3).to_string(index=False))
print(b.round(3).to_string(index=False))
a.to_csv("release/width_at_six.csv", index=False)
b.to_csv("release/paired_at_six.csv", index=False)
