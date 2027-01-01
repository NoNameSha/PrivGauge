"""Warm end-to-end timings on public Retail via literal self join and frequency evaluation."""

import time, numpy as np, csv, pathlib, json, duckdb, sys, hashlib
import opendp.prelude as dp
from common import nested

dp.enable_features("contrib")
t0 = time.perf_counter_ns()
d = pathlib.Path.cwd()
db = duckdb.connect(":memory:", config={"threads": 1})
file = d / "Retail_product_input.csv"
db.execute(
    "create table lines as select row_number() over() as rn,item from read_csv(?,header=true,delim=',',columns={'item':'VARCHAR'})",
    [str(file)],
)
db.execute("""create table profile as with p as (select item,count(*) m from lines group by item)
            select item,m,row_number() over(order by m desc,item)-1 as g from p where 2*m-1>(select max(m) from p)""")
caps = np.array([m[0] for m in db.execute("select m from profile order by g").fetchall()], int)
assert list(caps) == json.loads((d / "public/Retail_product-0.json").read_text())["capacities"]
G = len(caps)
M = max(caps)
db.execute(
    """create table fixed as select g::integer g,row_number() over(partition by g order by rn)::integer j from lines join profile using(item)"""
)
assert db.execute("select count(*) from fixed").fetchone()[0] == 35657
meas = dp.m.make_laplace(
    dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=2.0 * M
)
print(
    "DuckDB",
    duckdb.__version__,
    "data and setup ms",
    (time.perf_counter_ns() - t0) / 1e6,
    "lines",
    sum(caps),
    flush=True,
)
with (d / "public_crossings.csv").open() as f:
    horizons = {r["method"]: r for r in csv.DictReader(f) if r["key"] == "Retail_product"}
plans = [
    (mode, k, int(float(horizons["Nested" + str(k)][series])))
    for series in ("first", "latest")
    for mode in ("join", "freq")
    for k in (1, 128)
    if horizons["Nested" + str(k)][series]
    and np.isfinite(float(horizons["Nested" + str(k)][series]))
]
plans = list(dict.fromkeys(plans))
if not plans:
    raise RuntimeError("All timing horizons are censored.")


def call(k, mode, x):
    # Each public assignment is sent as one binary string.
    mask = (x.ravel() + 48).astype(np.uint8).tobytes().decode("ascii")
    front = f"with included as materialized (select g from fixed where j>{k} or substr(?,g*{k}+j,1)='1') "
    query = front + (
        "select a.g,count(*) from included a join included b on a.g=b.g group by a.g order by a.g"
        if mode == "join"
        else "select g,count(*)*count(*) from included group by g order by g"
    )
    center = [v for _, v in db.execute(query, [mask]).fetchall()]
    return meas(center), center


def run(i, mode, k, b):
    seed = 8981212 + 19 * i + k
    start = time.perf_counter_ns()
    rng = np.random.default_rng(seed)
    c = (caps[:, None] - k + np.arange(k + 1)[None, :]) ** 2
    x = rng.integers(0, 2, size=(b, G, k), dtype=np.uint8)
    before = time.perf_counter_ns()
    rows = [call(k, mode, mask) for mask in x]
    mid = time.perf_counter_ns()
    y = np.asarray([v for v, _ in rows])
    j = x.sum(axis=-1, dtype=np.int32)
    u, v = nested(c, y[None, ...], j[None, ...], s=2.0 * M, e=0.5, a=0.05)
    end = time.perf_counter_ns()
    assert np.array_equal([vals for _, vals in rows], (caps - k + j) ** 2)
    print(i, mode, k, b, (end - start) / 1e6, flush=True)
    return (i, mode, k, b, (end - start) / 1e6, (mid - before) / 1e6, (end - mid) / 1e6)


def main(tag, n):
    with open(tag + ".csv", "x") as f:
        w = csv.writer(f)
        w.writerow("trial mode k B total SQL_noise decide".split())
        for i in range(-1, n):
            for z in range(len(plans)):
                j = (i + z) % len(plans)
                data = run(i, *plans[j])
                if i >= 0:
                    w.writerow(data)
            f.flush()
    import pandas as pd

    df = pd.read_csv(tag + ".csv")
    print(
        df.groupby(["mode", "k", "B"])[["total", "SQL_noise", "decide"]].quantile(
            [0.25, 0.50, 0.75]
        )
    )


main(sys.argv[1], int(sys.argv[2]))
