"""Build the C.1 plans from the UCI archives and optional Chicago payments."""

from collections import defaultdict, Counter
from pathlib import Path
from zipfile import ZipFile
import hashlib, json, sys, csv
from decimal import Decimal


def generate(name, archive, src, out):
    import catalogue

    rows = defaultdict(list)
    if name == "Chicago":
        with archive.open(newline="") as stream:
            for g, k, w in list(csv.reader(stream))[1:]:
                amount = int(Decimal(w) * 100)
                rows[g, k].append((max(0, amount), int(amount >= 1000000)))
        assert sum(map(len, rows.values())) == (
            116144 if archive.name == "payments_original.csv" else 116156
        )
    else:
        with ZipFile(archive) as z:
            for _, g, k, w, r in catalogue.records(name, z):
                rows[g, k].append((int(w), int(r)))
    total = {}
    for (g, k), a in rows.items():
        L = sum(x for x, y in a)
        R = sum(y for x, y in a)
        H = max(x for x, y in a)
        if L and R:
            total[g, k] = [L, R, H, sum(x > 0 for x, y in a)]
    result = {}
    for mode in ("C", "D"):
        width = 3 if mode == "D" and name == "Chicago" else 6
        A = max(
            max(l if mode == "D" else c, r * (h if mode == "D" else 1))
            for l, r, h, c in total.values()
        )
        groups = {}
        delta = 0
        for (g, key), (L, R, H, count) in sorted(total.items()):
            if mode == "C":
                L = count
            evaluate = lambda x: x[1] * L + x[0] * (R - x[1])
            a = [(int(x > 0) if mode == "C" else x, r) for x, r in rows[g, key] if x or r]
            delta = max(delta, max(map(evaluate, a)))
            both = [v for v in a if all(v)]
            if len(both) < width or max(map(evaluate, both)) <= A:
                continue
            if mode == "C":
                chosen = both[:6]
                single = [v for v in a if not all(v)]
                if single:
                    chosen[-1] = max(single, key=evaluate)
            else:
                uniq = sorted(set(v for v in both if evaluate(v) > A))
                if len(uniq) >= width:
                    chosen = [uniq[round(i * (len(uniq) - 1) / (width - 1))] for i in range(width)]
                else:
                    chosen = uniq[:]
                    rest = Counter(both) - Counter(chosen)
                    chosen += sorted(rest.elements(), key=evaluate, reverse=True)[
                        : width - len(chosen)
                    ]
            assert len(chosen) == width
            pref = (max(map(evaluate, chosen)), sum(map(evaluate, chosen)))
            if g not in groups or pref > groups[g][0]:
                groups[g] = (pref, dict(L=L, R=R, rows=chosen))
        result[mode] = dict(A=A, Delta=delta, groups=[q[1] for q in groups.values()])
    if name == "Chicago":
        return result
    for mode in ("S2", "S3"):
        groups = []
        # Use the aggregate and price multiset already prepared by the weighted option.
        cfg = (out / (name + "-" + mode + ".cfg")).read_text().splitlines()
        G, A, _ = map(int, cfg[0].split())
        for line in cfg[1:]:
            L, R, _, *prices = map(int, line.split())
            assert len(prices) == 24
            groups.append(dict(L=L + sum(prices), R=R + 24, rows=[(w, 1) for w in prices]))
        assert len(groups) == G and A == result["D"]["A"]
        result[mode] = dict(A=A, Delta=result["D"]["Delta"], groups=groups)
    return result


if __name__ == "__main__":
    src, uci, out = map(Path, sys.argv[1:4])
    sys.path.insert(0, str(src.resolve()))
    allp = {}
    for dataset, n in (("Beijing", 501), ("Click", 553), ("Retail", 352)):
        path = uci / (str(n) + ".zip")
        assert hashlib.sha256(path.read_bytes()).hexdigest() in (src / "sources.sha256").read_text()
        for mode, plan in generate(dataset, path, src, out).items():
            allp[dataset + mode] = plan
            print(dataset + mode, "charge", plan["A"], "groups", len(plan["groups"]), flush=True)
    path = uci / "payments_original.csv"
    if not path.exists():
        path = uci / "chicago.csv"
    if path.exists() and path.name == "chicago.csv":
        assert (
            hashlib.sha256(path.read_bytes()).hexdigest()
            == "f6f89505ab2855732285e82e81bdb07f1032fdd891947e33e0c09fd5760e0dae"
        )
    if path.exists():
        print("Chicago source", path.name)
        for mode, plan in generate("Chicago", path, src, out).items():
            allp["Chicago" + mode] = plan
            print("Chicago" + mode, "charge", plan["A"], "groups", len(plan["groups"]), flush=True)
    # Check the plan names, group counts and candidate widths.
    expected = {
        name + label for name in ("Beijing", "Click", "Retail") for label in ("C", "D", "S2", "S3")
    }
    if path.exists():
        expected.update({"ChicagoC", "ChicagoD"})
    assert set(allp) == expected
    for key, plan in allp.items():
        assert plan["A"] > 0 and len(plan["groups"]) > 0, key
        for row in plan["groups"]:
            width = 24 if key.endswith(("S2", "S3")) else (3 if key == "ChicagoD" else 6)
            assert len(row["rows"]) == width, key
    Path("catalogues.json").write_text(json.dumps(allp, indent=1) + "\n")
    print("Profiles rebuilt:", len(allp))
