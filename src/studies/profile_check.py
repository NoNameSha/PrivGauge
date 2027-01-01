"""Read original UCI archives and independently verify every center in DuckDB."""

from pathlib import Path
import os, hashlib, zipfile, io, openpyxl, csv, json
import duckdb

src = Path(os.environ["UCIDIR"])
data = []
for data_id in (553, 352):
    z = src / (str(data_id) + ".zip")
    digest = hashlib.sha256(z.read_bytes()).hexdigest()
    archive = zipfile.ZipFile(z)
    if data_id == 352:
        book = openpyxl.load_workbook(
            io.BytesIO(archive.read("Online Retail.xlsx")), read_only=True, data_only=True
        )
        codes = [str(x[1]) for x in book.active.iter_rows(min_row=2, values_only=True)]
        assert len(codes) == 541909
        jobs = {"Retail_product": codes}
    else:
        it = csv.reader(io.TextIOWrapper(archive.open("e-shop clothing 2008.csv")), delimiter=";")
        next(it)
        rows = [("-".join(row[:3]), row[6]) for row in it]
        assert len(rows) == 165474
        jobs = {
            "Click_date": [d for d, c in rows],
            "Click_date-category": [d + "|" + c for d, c in rows],
        }
    for key, groups in jobs.items():
        db = duckdb.connect(":memory:", config={"threads": 2})
        zfile = Path(key + "_input.csv")
        with zfile.open("w") as stream:
            w = csv.writer(stream)
            w.writerow(["item"])
            w.writerows((k,) for k in groups)
        db.execute(
            "create table lines as select row_number() over() as rn,item from read_csv(?,header=true,delim=',',columns={'item':'VARCHAR'})",
            [str(zfile)],
        )
        assert db.execute("select count(*) from lines").fetchone()[0] == len(groups)
        db.execute("""CREATE TABLE good AS WITH ag AS (SELECT item,count(*) AS m FROM lines GROUP BY item)
            SELECT item,m FROM ag WHERE 2*m-1>(SELECT MAX(m) FROM ag) ORDER BY m DESC,item""")
        chosen = db.execute("select item,m from good order by m desc,item").fetchall()
        meta = json.loads((Path("public") / (key + "-0.json")).read_text())
        assert [m for t, m in chosen] == meta["capacities"]
        db.execute(
            "create table eligible as select item,rn,row_number() over(partition by item order by rn) j from lines join good using(item)"
        )
        db.execute(
            "create table subsets as select k,t,item,count(*)::bigint n from (select 1 k union all select 128) cross join range(129) r(t) cross join eligible where t<=k and j>k-t group by k,t,item"
        )
        derived = db.execute("select item,k,t,n*n from subsets").fetchall()
        m = dict(chosen)
        assert len(derived) == len(chosen) * (129 + 2)
        assert all(count == (m[item] - k + t) ** 2 for item, k, t, count in derived)
        # Three endpoint checks with literal equijoins, all groups.
        for s in (0, 1, 128):
            ref = db.execute(f"""with present as (select * from eligible where j>{s})
                   select a.item,count(*) from present a join present b on a.item=b.item group by a.item""").fetchall()
            assert dict(ref) == {k: (v - s) ** 2 for k, v in m.items()}
        print(key, chosen[0], len(derived), "OK", flush=True)
        data.append(
            dict(
                key=key,
                rows=len(groups),
                groups=len(chosen),
                M=max(m.values()),
                source=z.name,
                sha256=digest,
                duckdb=duckdb.__version__,
                centers=len(derived),
                literal_checks=3 * len(m),
            )
        )
        db.close()
with Path("profile_check.csv").open("w") as stream:
    w = csv.DictWriter(stream, fieldnames=list(data[0]))
    w.writeheader()
    w.writerows(data)
