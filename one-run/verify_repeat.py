"""Check that each run used its own pilot, then compare the arm summaries."""
import argparse
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import mean, median
from streams import describe

def read(path, legacy=False):
    manifest = path / "streams.json"
    if manifest.exists():
        streams = json.loads(manifest.read_text())
        os.environ["PG_RUN_ID"] = streams["run_id"]
        if streams != describe():
            raise ValueError(f"{path} has inconsistent stream metadata")
    elif legacy:
        os.environ["PG_RUN_ID"] = "original"
        streams = describe()
    else:
        raise ValueError(f"Missing stream metadata in {path}")
    files = {}
    for line in (path / "plans.sha").read_text().splitlines():
        checksum, name = line.split()
        if Path(name).name != name or not name.startswith("lock-"):
            raise ValueError(f"Unexpected pilot file {name}")
        raw = (path / name).read_bytes()
        if sha256(raw).hexdigest() != checksum:
            raise ValueError(f"Pilot changed during evaluation for {name}")
        plan = json.loads(raw)
        files[plan["key"]] = plan
    with (path / "summary.csv").open() as handle:
        records = list(csv.DictReader(handle))
    methods = ("PrivGauge", "Adaptive", "Xiang", "fDP", "PAABT")
    if (len(files) != 7 or len(records) != 35 or
            {(r["task"],r["method"]) for r in records} != {(t,m) for t in files for m in methods}):
        raise ValueError(f"Incomplete set of tasks or methods in {path}")
    for row in records:
        selection = files[row["task"]]["plans"][row["method"]]
        if [int(row["k_detect"]),int(row["k_estimate"])] != [selection[5][1],selection[-1][1]]:
            raise ValueError("Output width differs from frozen pilot")
    print("Run", streams["run_id"])
    print("Method       power(%)  FPR(%)     meanL  median B80")
    for method in methods:
        rows = [r for r in records if r["method"] == method]
        p,f,l = (mean(float(r[key]) for r in rows) for key in ("power6","fpr6","meanL"))
        b = median(float("inf") if r["B80"].startswith(">") else int(r["B80"]) for r in rows)
        if any(r["B80"].startswith(">") and int(r["B80"][1:]) < b for r in rows):
            b = "censored"
        print(f"{method:11} {p*100:8.3f} {f*100:8.3f} {l:9.5f} {b}")
    return streams["namespace_sha256"], files

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("replicate", type=Path)
    parser.add_argument("--legacy-original", action="store_true",
                        help="Allow the original archived pilot without streams.json")
    opts = parser.parse_args()
    left, a = read(opts.original, opts.legacy_original)
    right, b = read(opts.replicate)
    if left == right or a.keys() != b.keys():
        raise ValueError("Need distinct stream identifiers and identical query menus")
    if any(a[q]["all"] == b[q]["all"] for q in a):
        raise ValueError("Found duplicate pilot estimates")
    print("Distinct random streams and pilot estimates confirmed for seven tasks.")
