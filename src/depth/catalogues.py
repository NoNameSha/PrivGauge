"""Build group-size profiles and filtered counts from the public archives."""

import collections as co, csv, io, json, zipfile as z
from pathlib import Path
import openpyxl, os
from hashlib import sha256

DATA = Path(os.environ["DATA"]).resolve()
for spec in (Path(__file__).resolve().parents[1] / "sources.sha256").read_text().splitlines():
    h, name = spec.split()
    if sha256((DATA / name).read_bytes()).hexdigest() != h:
        raise ValueError("Wrong archive " + name)

from decimal import Decimal, ROUND_HALF_UP


def rounded(value, scale=1):
    return int((Decimal(str(value)) * scale).to_integral_value(rounding=ROUND_HALF_UP))


capacity = {}


def counts(name, values):
    capacity[name] = sorted(values, reverse=True)
    print(
        name,
        sum(values),
        capacity[name][:4],
        sum(2 * x - 1 > max(values) for x in values),
        flush=True,
    )


def filtered(name, groups):
    A = max(max(v[:2]) for v in groups.values())
    rows = [[l, r, d] for l, r, d in groups.values() if d >= 6 and l + r - 1 > A]
    rows.sort(reverse=True)
    print(name, A, len(rows), rows[:3], flush=True)
    Path(name + ".json").write_text(json.dumps(dict(A=A, groups=rows)) + "\n")


bj = co.defaultdict(lambda: [0, 0, 0])
raw = z.ZipFile(DATA / "501.zip")
src = z.ZipFile(io.BytesIO(raw.read("PRSA2017_Data_20130301-20170228.zip")))
ns = []
for f in sorted(src.namelist()):
    if not f.endswith(".csv") or "__MACOSX" in f:
        continue
    n = 0
    for row in csv.DictReader(io.TextIOWrapper(src.open(f))):
        n += 1
        l = row["PM2.5"] != "NA" and 25 <= rounded(row["PM2.5"]) <= 75
        r = row["PM10"] != "NA" and 50 <= rounded(row["PM10"]) <= 150
        a = bj[f]
        a[0] += l
        a[1] += r
        a[2] += l and r
    ns.append(n)
counts("Beijing station", ns)
filtered("Beijing", bj)
click = z.ZipFile(DATA / "553.zip")
date = co.Counter()
cat = co.Counter()
it = csv.reader(io.TextIOWrapper(click.open("e-shop clothing 2008.csv")), delimiter=";")
next(it)
for r in it:
    date[tuple(r[:3])] += 1
    cat[tuple(r[:3] + [r[6]])] += 1
counts("Click date", list(date.values()))
counts("Click date-category", list(cat.values()))
if (DATA / "trips.parquet").is_file():
    import duckdb

    routes = (
        duckdb.connect(config={"threads": 1})
        .execute(
            "select count(*) from read_parquet(?) group by PULocationID, DOLocationID",
            [str(DATA / "trips.parquet")],
        )
        .fetchall()
    )
    counts("TLC route", [a for (a,) in routes])
payments_path = DATA / "payments_original.csv"
if not payments_path.is_file():
    payments_path = DATA / "payments.csv"
if payments_path.exists():
    vendor = co.Counter()
    day = co.Counter()
    for row in csv.DictReader(payments_path.open()):
        vendor[row["vendor_name"]] += 1
        day[row["check_date"]] += 1
    if sum(vendor.values()) not in (116144, 116156):
        raise ValueError("Unexpected payment snapshot")
    print("Chicago count snapshot", payments_path.name, sum(vendor.values()))
    counts("Chicago payee", list(vendor.values()))
    counts("Chicago day", list(day.values()))
retail = co.defaultdict(lambda: [0, 0, 0])
book = openpyxl.load_workbook(
    io.BytesIO(z.ZipFile(DATA / "352.zip").read("Online Retail.xlsx")),
    read_only=True,
    data_only=True,
)
p = co.Counter()
hour = co.Counter()
for inv, stock, desc, q, t, price, *rest in book.active.iter_rows(min_row=2, values_only=True):
    p[str(stock)] += 1
    hour[t.hour] += 1
    if str(inv).startswith("C"):
        continue
    l = q > 0 and 1 <= rounded(price, 100) <= 1000
    r = rounded(price, 100) > 0 and q >= 2
    a = retail[t.hour]
    a[0] += l
    a[1] += r
    a[2] += l and r
counts("Retail product", list(p.values()))
counts("Retail hour", list(hour.values()))
filtered("Retail", retail)

# Retain groups whose full deletion effect exceeds the one-alias bound.
with open("profiles.cfg", "x") as out:
    for name, v in capacity.items():
        g = [m for m in v if 2 * m - 1 > v[0]]
        assert g and g == sorted(g, reverse=True)
        print(name.replace(" ", "_"), len(g), *g, file=out)
names = {
    "Retail product": "Retail_product",
    "Click date": "Click_date",
    "Beijing station": "Beijing_station",
}
catalog = {}
for name, key in names.items():
    v = capacity[name]
    g = [m for m in v if 2 * m - 1 > v[0]]
    catalog[key] = dict(capacities=g, raw=sum(v), groups=len(g))
Path("catalog.json").write_text(json.dumps(catalog, indent=2) + "\n")
Path("population_sizes.json").write_text(
    json.dumps({k: sum(v) for k, v in capacity.items()}, indent=2) + "\n"
)
