"""Prepare the public relations and SQL sufficient statistics for fixed-pair and weighted studies."""

from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import csv, hashlib, io, json, sqlite3, sys, time, zipfile


def rnd(x, scale=1):
    return int((Decimal(str(x)) * scale).to_integral_value(rounding=ROUND_HALF_UP))


def records(dataset, archive):
    if dataset == "Beijing":
        zip2 = zipfile.ZipFile(io.BytesIO(archive.read("PRSA2017_Data_20130301-20170228.zip")))
        for path in sorted(zip2.namelist()):
            if not path.endswith(".csv") or "__MACOSX" in path:
                continue
            for row in csv.DictReader(io.TextIOWrapper(zip2.open(path))):
                pm = 0 if row["PM2.5"] == "NA" else rnd(row["PM2.5"])
                dust = 0 if row["PM10"] == "NA" else rnd(row["PM10"])
                yield (
                    row["station"],
                    row["station"],
                    "0",
                    (pm if 25 <= pm <= 75 else 0),
                    int(50 <= dust <= 150),
                )
    elif dataset == "Retail":
        import openpyxl

        book = openpyxl.load_workbook(
            io.BytesIO(archive.read("Online Retail.xlsx")), read_only=True, data_only=True
        )
        for invoice, code, desc, qty, stamp, price, *_ in book.active.iter_rows(
            min_row=2, values_only=True
        ):
            p = rnd(price, 100)
            ok = not str(invoice).startswith("C")
            yield (
                str(code),
                str(stamp.hour),
                "0",
                (p if ok and qty > 0 and 1 <= p <= 1000 else 0),
                int(ok and p > 0 and qty >= 2),
            )
    elif dataset == "Click":
        lines = csv.reader(
            io.TextIOWrapper(archive.open("e-shop clothing 2008.csv")), delimiter=";"
        )
        next(lines)
        for row in lines:
            day = "-".join(row[:3])
            yield (
                day,
                day,
                row[6],
                (int(row[11]) if int(row[3]) > 0 and int(row[13]) <= 3 else 0),
                int(int(row[3]) > 1 and int(row[12]) == 1),
            )
    else:
        raise ValueError(dataset)


def prepare(name, source, out):
    num, n = {"Retail": (352, 541909), "Beijing": (501, 420768), "Click": (553, 165474)}[name]
    path = source / f"{num}.zip"
    t = time.perf_counter()
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE src(s TEXT, g TEXT, k TEXT, w INTEGER, b INTEGER)")
    db.executemany("INSERT INTO src VALUES(?,?,?,?,?)", records(name, zipfile.ZipFile(path)))
    assert db.execute("SELECT count(*) FROM src").fetchone()[0] == n
    t1 = time.perf_counter()
    counts = db.execute("SELECT s,count(*) AS m FROM src GROUP BY s ORDER BY m DESC,s").fetchall()
    M = counts[0][1]
    square = [(s, m) for s, m in counts if 2 * m - 1 > M]
    t2 = time.perf_counter()
    db.execute("CREATE TABLE totals AS SELECT g,k,sum(w) L,sum(b) R,max(w) H FROM src GROUP BY g,k")
    rows = db.execute("SELECT g,k,L,R,H FROM totals WHERE L>0 AND R>0 ORDER BY g,k").fetchall()
    A = max(max(L, R * H) for g, k, L, R, H in rows)
    db.execute("CREATE INDEX keys ON src(g,k,w,b)")
    mult = defaultdict(Counter)
    for g, k, w, nr in db.execute(
        "SELECT g,k,w,count(*) FROM src WHERE w>0 AND b=1 GROUP BY g,k,w"
    ):
        mult[g, k][w] = nr
    byout = defaultdict(list)
    delta = A
    full = Counter()
    for g, k, L, R, H in rows:
        full[g] += L * R
        both = mult[g, k]
        if both:
            step = L + max(both) * (R - 1)
            delta = max(step, delta)
            if step > A and sum(both.values()) >= 6:
                byout[g].append(dict(g=g, k=k, L=L, R=R, d=step, hist=dict(sorted(both.items()))))
    groups = []
    for g, opts in sorted(byout.items()):
        q = max(opts, key=lambda item: item["d"])
        q["other"] = full[g] - q["L"] * q["R"]
        groups.append(q)
    assert max(q["d"] for q in groups) == delta > A
    groups.sort(key=lambda q: (-q["d"], q["g"], q["k"]))
    t3 = time.perf_counter()
    # Independent SQL checks on all keys plus literal, sampled self-joins on each chosen key.
    db.execute("CREATE INDEX join_keys ON totals(g,k)")
    check = dict(
        db.execute("SELECT x.g,SUM(x.w*t.R) FROM src x JOIN totals t USING(g,k) GROUP BY x.g")
    )
    assert all(val == full.get(g, 0) for g, val in check.items())
    for q in groups:
        g, k = q["g"], q["k"]
        w = max(q["hist"])
        target = db.execute(
            "SELECT rowid FROM src WHERE g=? AND k=? AND w=? AND b=1 ORDER BY rowid LIMIT 1",
            (g, k, w),
        ).fetchone()[0]
        deleted = db.execute(
            "SELECT sum(w)*sum(b) FROM src WHERE g=? AND k=? AND rowid!=?", (g, k, target)
        ).fetchone()[0]
        assert deleted + q["other"] == full[g] - q["d"]
        for off in (0, target):
            sql = """WITH t AS MATERIALIZED (SELECT w,b FROM src WHERE g=? AND k=? AND rowid!=?
               ORDER BY rowid=? DESC,rowid LIMIT 512)
               SELECT (SELECT sum(a.w) FROM t a CROSS JOIN t z WHERE z.b=1),
                      (SELECT sum(w)*sum(b) FROM t)"""
            x, y = db.execute(sql, (g, k, off, target)).fetchone()
            assert (x or 0) == (y or 0)
    db.close()
    spec = dict(
        name=name,
        source=num,
        rows=n,
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        load_s=t1 - t,
        count_s=t2 - t1,
        weighted_s=t3 - t2,
        A=A,
        delta=delta,
        groups=groups,
        square=square,
    )
    out.mkdir(exist_ok=True, parents=True)
    (out / f"{name}.json").write_text(json.dumps(spec, indent=1))
    print(name, n, M, len(square), A, delta, len(groups), t1 - t, t2 - t1, t3 - t2, flush=True)
    for q in groups:
        print(
            q["g"],
            q["k"],
            q["L"],
            q["R"],
            q["d"],
            "max counts",
            max(q["hist"].items()),
            [max((w for w, c in q["hist"].items() if c >= k), default=0) for k in (6, 20, 24)],
            "dispersion",
            len([w for w in q["hist"] if q["L"] + w * (q["R"] - 1) > A]),
            flush=True,
        )


if __name__ == "__main__":
    prepare(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]))
