"""Check public group sizes and masked count answers against SQL joins."""

import csv, io, hashlib, json, zipfile, os
from pathlib import Path
import duckdb, numpy as np, openpyxl, scipy, importlib.metadata as md

print(duckdb.__version__, md.version("opendp"), scipy.__version__, np.__version__, flush=True)
cfg = {}
for line in Path(os.environ["SRC"], "profiles.cfg").read_text().splitlines():
    key, G, *cap = line.split()
    cfg[key] = list(map(int, cap))
base = Path(os.environ["DATA"])
names = {"Retail_product": 352, "Beijing_station": 501, "Click_date": 553}
expect = {
    352: "f5385cbb54bbebf7196389109c6b0621faab0c304e3702548165e71c84aede8b",
    501: "b04da438b2f331ac0ffd45aebdfec0d20d2367feb5f6948c4b1f7ce1191e33c4",
    553: "de43f67460aeb49fd879cb7db3d7d654a5f83e8d6ec466820573ef8a6255a7c6",
}


def get(z, i):
    if i == 352:
        book = openpyxl.load_workbook(
            io.BytesIO(z.read("Online Retail.xlsx")), read_only=True, data_only=True
        )
        return [str(r[1]) for r in book.active.iter_rows(min_row=2, values_only=True)]
    if i == 501:
        inner = zipfile.ZipFile(io.BytesIO(z.read("PRSA2017_Data_20130301-20170228.zip")))
        data = []
        for name in sorted(inner.namelist()):
            if name.split("/")[-1].startswith("PRSA_Data_") and name.endswith(".csv"):
                rows = csv.DictReader(io.TextIOWrapper(inner.open(name), encoding="utf-8-sig"))
                data.extend(row["station"] for row in rows)
        return data
    it = csv.reader(io.TextIOWrapper(z.open("e-shop clothing 2008.csv")), delimiter=";")
    next(it)
    return ["-".join(r[:3]) for r in it]


catalog = {}
for name in ["Click_date", "Beijing_station", "Retail_product"]:
    i = names[name]
    path = base / (str(i) + ".zip")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest == expect[i]
    data = get(zipfile.ZipFile(path), i)
    print(name, len(data), flush=True)
    assert len(data) == {501: 420768, 352: 541909, 553: 165474}[i]
    f = Path(name + "_input.csv")
    with f.open("w") as stream:
        w = csv.writer(stream)
        w.writerow(["item"])
        w.writerows((x,) for x in data)
    con = duckdb.connect(":memory:", config={"threads": 3})
    con.execute(
        "create table lines as select row_number() over() as rn,item from read_csv(?,header=true,delim=',',columns={'item':'VARCHAR'})",
        [str(f)],
    )
    assert con.execute("select count(*) from lines").fetchone()[0] == len(data)
    con.execute("""CREATE TABLE good AS WITH ag AS (SELECT item,count(*) AS m FROM lines GROUP BY item)
        SELECT item,m FROM ag WHERE 2*m-1>(SELECT MAX(m) FROM ag) ORDER BY m DESC,item""")
    chosen = con.execute("select item,m from good order by m desc,item").fetchall()
    cap = [m for t, m in chosen]
    assert cap == cfg[name] and min(cap) >= 128
    con.execute(
        "create table eligible as select item,rn,row_number() over(partition by item order by rn) j from lines join good using(item)"
    )
    evals = con.execute(
        "select item,t,count(*)::bigint n from eligible cross join range(129) r(t) where j>t group by item,t"
    ).fetchall()
    counts = dict(chosen)
    assert len(evals) == 129 * len(chosen)
    assert all(n**2 == (counts[k] - t) ** 2 for k, t, n in evals)
    # Literal self joins on row subsets on every profile. Use single group for Beijing if needed.
    for s in [0, 63, 128]:
        lit = con.execute(
            f"with keep as (select * from eligible where j>{s}) select a.item,count(*) from keep a join keep b on a.item=b.item group by a.item"
        ).fetchall()
        assert dict(lit) == {k: (v - s) ** 2 for k, v in counts.items()}
        print(name, "literal join verified", s, flush=True)
    catalog[name] = dict(
        capacities=cap, raw=len(data), groups=len(cap), digest=digest, states=len(evals)
    )
    print(name, catalog[name], flush=True)
    con.close()
Path("catalog.json").write_text(json.dumps(catalog, indent=2) + "\n")
