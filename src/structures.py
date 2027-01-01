"""Check repeated aliases, count caps and a public dimension for D.3."""

import csv, ctypes as ct, io, json, os, sys, time, zipfile
from pathlib import Path
from collections import Counter, defaultdict
from statistics import median
import numpy as np
import duckdb
from grid_study import noise
from statistics_check import rates, gain


def merge(ms, arity, incremental):
    totals = np.array([0], np.int64)
    weights = np.array([1], np.int64)
    peak = 1
    for m in ms:
        c = (int(m) - 2 + np.arange(3)) ** arity
        v = (totals[:, None] + c).ravel()
        u = (weights[:, None] * np.array([1, 2, 1])).ravel()
        peak = max(peak, len(v))
        if incremental:
            totals, idx = np.unique(v, return_inverse=True)
            weights = np.bincount(idx, weights=u).astype(np.int64)
        else:
            totals, weights = v, u
    if not incremental:
        totals, idx = np.unique(totals, return_inverse=True)
        weights = np.bincount(idx, weights=weights).astype(np.int64)
    assert int(weights.sum()) == 4 ** len(ms)
    return totals, weights, peak


def views(data):
    with zipfile.ZipFile(data / "553.zip") as src:
        reader = csv.reader(io.TextIOWrapper(src.open("e-shop clothing 2008.csv")), delimiter=";")
        next(reader)
        for v in reader:
            yield v


def structures(data):
    # The SQL check uses compact public fixtures and controlled states to
    # keep materialization bounded even for large original frequency tables.
    click = Counter(("-".join(v[:3]), v[6]) for v in views(data))
    path = data / "payments_original.csv"
    if not path.exists():
        path = data / "payments.csv"
    loads = {"click": click}
    if path.is_file():
        with path.open() as f:
            loads["payments"] = Counter(
                (r["check_date"], r["vendor_name"]) for r in csv.DictReader(f)
            )
    db = duckdb.connect(config={"threads": 1})
    with open("joins.csv", "x") as chk, open("merging.csv", "x") as out:
        check = csv.writer(chk)
        times = csv.writer(out)
        check.writerow(["dataset", "days", "arity", "states_checked"])
        times.writerow(["keys", "days", "repetition", "method", "ms", "peak_terms"])
        for dataset, counts in loads.items():
            days = defaultdict(list)
            for (day, key), n in counts.items():
                if n >= 2:
                    days[day].append((n, key))
            fixtures = []
            for d, day in enumerate(sorted(days)):
                days[day].sort(key=lambda x: (-x[0], x[1]))
                for j, (n, key) in enumerate(days[day][:12]):
                    fixtures.append((d, j, min(n, 6)))
            db.execute("create or replace table cap(d int,j int,m int)")
            db.executemany("insert into cap values (?,?,?)", fixtures)
            for a in (2, 3):
                total = 0
                for removed in (0, 1, 2):
                    db.execute(
                        "create or replace temp table f as select d,j from cap, range(0,m-?) t(i)",
                        [removed],
                    )
                    query = "select a.d,count(*) from f a join f b using(d,j)"
                    if a == 3:
                        query += " join f c using(d,j)"
                    got = dict(db.execute(query + " group by a.d").fetchall())
                    expected = Counter()
                    for d, j, m in fixtures:
                        expected[d] += (m - removed) ** a
                    assert all(got.get(d, 0) == v for d, v in expected.items())
                    total += len(expected)
                check.writerow([dataset, len(days), a, total])
            if dataset != "payments":
                continue
            for size in (2, 12):
                cases = [[n for n, key in row[:size]] for row in days.values() if len(row) >= size]
                if not cases:
                    continue
                for trial in range(-1, 5):
                    ref = None
                    for mode in (True, False):
                        begin = time.perf_counter()
                        curves = [merge(row, 2, mode) for row in cases]
                        dt = (time.perf_counter() - begin) * 1000
                        if ref is not None:
                            for (x, w, _), (a, b, _) in zip(ref, curves):
                                assert np.array_equal(x, a) and np.array_equal(w, b)
                        else:
                            ref = curves
                        if trial >= 0:
                            times.writerow(
                                [
                                    size,
                                    len(cases),
                                    trial,
                                    "merge" if mode else "direct",
                                    dt,
                                    max(v[2] for v in curves),
                                ]
                            )
                            out.flush()
    db.close()


def interval_test(c, eps, scale, true_scale, n, b, seed):
    g, k = c.shape[0], c.shape[1] - 1
    x = np.random.default_rng(seed).binomial(k, 0.5, (n, b, g)).astype(np.int32)
    c = np.ascontiguousarray(c, np.int64)
    y = np.ascontiguousarray(c[np.arange(g), x] + noise(true_scale, x.shape), np.int64)
    lib = ct.CDLL(str(Path(os.environ["BUILD"]) / "general.so"))
    fn = lib.two_scores
    fn.argtypes = [ct.c_int] * 4 + [ct.c_double] * 2 + [ct.c_void_p] * 4
    fn.restype = None
    out = np.zeros((n, b, 2))
    fn(k, g, n, b, eps, scale, c.ctypes.data, y.ctypes.data, x.ctypes.data, out.ctypes.data)
    assert np.all((out >= 0) & (out <= 1))
    return out


def capped():
    # Pure specified-scale experiment, independent of library accounting.
    k = 8
    c = np.tile(np.minimum(24 + np.arange(k + 1), 32) ** 2, (128, 1))
    with open("capped.csv", "x") as f:
        w = csv.writer(f)
        w.writerow(["external_epsilon", "requested_epsilon", "method", "rate_pct", "lo", "hi"])
        for j, request in enumerate((2, 0.5)):
            y = interval_test(c, 0.5, 64.0, 128 / request, 64, 1, 102310 + j)
            for z, name in enumerate(("Nested", "Binary")):
                w.writerow([0.5, request, name, *rates(y[:, 0, z], 4)])


def dimension(data):
    # The external map assigns each Clickstream row to a group and product.
    with (data / "dimension_map.csv").open() as f:
        rows = {int(v["index"]): v for v in csv.DictReader(f)}
    products = defaultdict(set)
    count = Counter()
    for i, v in enumerate(views(data)):
        if i not in rows:
            continue
        item = rows[i]
        key = item["group"]
        if int(v[1]) == 4:
            products[key].add(item["product"])
        else:
            count[key] += 1
    groups = [(products[key], count[key]) for key in sorted(count) if products[key]]
    if not groups:
        raise ValueError("The mapping has no shared groups.")
    A = max(len(z) * n for z, n in groups)
    delta = max(len(z) * (2 * n - 1) for z, n in groups)
    profile = [(len(z), n) for z, n in groups if n >= 128 and len(z) * (2 * n - 1) > A]
    if not profile:
        raise ValueError("No eligible groups in this map.")
    print("Public dimension", len(profile), "groups, A", A, "joint bound", delta)
    centers = np.asarray([a * (m - 128 + np.arange(129)) ** 2 for a, m in profile], np.int64)
    with open("dimension.csv", "x") as f:
        w = csv.writer(f)
        w.writerow("arm budget measure percent lo hi".split())
        for arm, n in enumerate((512, 128)):
            u = interval_test(centers, 0.5, 2 * A, 2 * (delta if arm else A), n, 32, 102350 + arm)
            for b in (6, 16, 32):
                for j, name in enumerate(("Nested", "Binary")):
                    w.writerow([arm, b, name, *rates(u[:, b - 1, j], 12)])
                if not arm:
                    w.writerow([arm, b, "gain", *gain(u[:, b - 1, 0] - u[:, b - 1, 1], 3)])


if __name__ == "__main__":
    if sys.argv[1] == "capped":
        capped()
    else:
        {"structures": structures, "dimension": dimension}[sys.argv[1]](Path(os.environ["DATA"]))
