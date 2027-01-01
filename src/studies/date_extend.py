"""Extend the one-bit date study beyond the initial budget grid."""

from common import *
import opendp.prelude as dp, json

dp.enable_features("contrib")
root = Path("public")
key = "Click_date"
t = []
for a in range(2):
    f = root / (key + "-" + str(a))
    m = json.loads(f.with_suffix(".json").read_text())
    cap = np.asarray(m["capacities"])
    n, b, g = m["N"], m["B"], m["G"]
    dtype = [("y", "<i8"), ("b", "u1"), ("j", "u1")]
    data = np.fromfile(f.with_suffix(".bin"), dtype=dtype).reshape(n, b, g)
    rng = np.random.default_rng(888033222 + a)
    draws = dp.m.make_laplace(
        dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(m["scale"])
    )
    extra = rng.integers(0, 2, size=(n, 32, g))
    if os.environ.get("WIDTH_INPUTS"):
        with np.load(
            Path(os.environ["WIDTH_INPUTS"]) / f"extension{a}.npz", allow_pickle=False
        ) as saved:
            assert np.array_equal(saved["bits"], extra)
            err = saved["noise"]
            assert err.shape == extra.shape and np.issubdtype(err.dtype, np.integer)
    else:
        err = np.array(draws([0] * extra.size)).reshape(extra.shape)
    np.savez("extension" + str(a) + ".npz", bits=extra, noise=err)
    bits = np.concatenate([data["b"], extra], axis=1)
    y = (cap - 1 + bits) ** 2 + np.concatenate([data["y"], err], axis=1)
    u, nd = nested(
        np.column_stack(((cap - 1) ** 2, cap**2)), y, bits, s=2 * cap.max(), e=0.5, a=0.05
    )
    original = np.fromfile(f.with_suffix(".scores"), float).reshape(n, b, 7)
    assert np.allclose(u[:, :b], original[:, :, 0], atol=1e-10, rtol=0)
    for j in range(b, u.shape[1]):
        p, l, h = rates(u[:, j], 3904)
        t.append(
            dict(
                key=key, G=g, N=n, arm=a, method="Nested1", B=j + 1, pct=p, lo=l, hi=h, family=3904
            )
        )
d = pd.DataFrame(t)
d.to_csv("extension_rates.csv", index=False)
print(d.query("arm==0 and lo>=80").head(3))
