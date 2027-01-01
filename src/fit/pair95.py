import os

"""Compare the two predictors used by the split-level rule on shared reports."""
from choose95 import *
from stats95 import readfit, bands, cross
from statistics_check import gain
import pandas as pd, math
from pathlib import Path
from scipy.special import gammaln, logsumexp


def quick(key, arm):
    c, s = public(key)
    data = produce(key, arm)
    libpair = ct.CDLL(str(Path("libpair95.so").resolve()))
    f2 = libpair.fit
    f2.argtypes = [ct.c_int] * 3 + [ct.c_double] + [ct.c_void_p] * 3
    f2.restype = None
    n, b, g = data.shape
    r = np.empty((n, b), np.uint8)
    f2(n, b, g, s, c.ctypes.data, data.ctypes.data, r.ctypes.data)
    assert r.min() >= 5 and r.max() <= 6
    j = np.arange(129)
    lp = gammaln(129) - gammaln(j + 1) - gammaln(129 - j) - 128 * np.log(2)
    ell = np.array(
        [
            np.log(np.tanh(0.5 / z)) + logsumexp(lp - abs(c - data[:4, ..., None]) / z, axis=-1)
            for z in [s, 1.5 * s]
        ]
    )
    assert np.array_equal(ell.sum(-1).cumsum(-1).argmax(0) + 5, r[:4])
    h, base = readfit(key, arm)
    higher = r[:, h - 1] == 6
    u = base["fixed"]
    v = np.load(getname(key, arm, "15"))["v"][:, 0].reshape(len(u), len(h))
    assert v.shape == u.shape
    return h, base, higher, np.where(higher, v, u)


def group(key):
    rows = []
    paired = []
    for arm in arms:
        h, rr, higher, selected = quick(key, arm)
        # Family across the 336 observed grid points and 360 paired differences.
        q = bands(selected, 336)
        for j, b in enumerate(h):
            rows.append([key, arm, b, higher[:, j].mean() * 100, *q[:, j] * 100])
            if b in budget:
                for name in rr:
                    paired.append([key, arm, b, name, *gain(selected[:, j] - rr[name][:, j], 360)])
        if len(h) == 128:
            print(key, arm, "SELECT2 crossing", *[cross(q[i]) for i in [0, 2, 1]], flush=True)
    return rows, paired


def describe():
    data = []
    paired = []
    with mp.Pool(min(3, int(os.environ.get("JOBS", "1")))) as p:
        for rows, diffs in p.map(group, keys):
            data += rows
            paired += diffs
    assert len(data) == 336 and len(paired) == 360
    out = Path("stats")
    df = pd.DataFrame(data, columns="key arm B percent3M power lower upper".split())
    pf = pd.DataFrame(paired, columns="key arm B vs diff lo hi".split())
    df.to_csv(out / "two_rates.csv", index=False)
    pf.to_csv(out / "two_contrasts.csv", index=False)
    print(
        df.query("key=='Retail_product' and B in [6,30,57,72,128]").round(4).to_string(index=False)
    )
    print(
        pf.query(
            "key=='Retail_product' and ((arm=='1000' and B==6) or (arm=='1500' and B in [57,72]))"
        )
        .round(4)
        .to_string(index=False)
    )
    print("ctrl", df[df.arm.str.endswith("null")].nlargest(3, "power"))
    B = pd.read_csv(out / "fresh_rates.csv", dtype={"arm": str})
    allx = pd.concat([df.assign(method="select2"), B])
    print(
        allx.query("B in [6,72] and arm in ['1000','1250','1500','1750']")
        .pivot(index=["key", "arm", "B"], columns="method", values="power")
        .round(3)
    )
    C = (
        pd.read_csv(out / "fresh_cross.csv", dtype={"arm": str})
        .query("arm=='1500'")
        .set_index("method")
    )
    print(
        "savings vs split",
        C.loc["split", "b80"] - C.loc["fit", "b80"],
        C.loc["split", "lower"] - C.loc["fit", "upper"],
        C.loc["split", "upper"] - C.loc["fit", "lower"],
    )


if __name__ == "__main__":
    describe()
