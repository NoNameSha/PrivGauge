"""Recompute the median costs from raw measurements before producing the tables."""
from pathlib import Path
import csv
import json
import numpy as np


def save(path, rows):
    with Path(path).open("w",newline="") as fp:
        writer = csv.DictWriter(fp,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


details = []
summary = []
for job in Path("jobs").read_text().splitlines():
    task,method = job.split()
    times = {}
    for row in json.loads(Path(f"timing/{task}-{method}.json").read_text()):
        trace = np.asarray(row.pop("trace_ns"))*1e-6
        assert trace.shape==(21,2) and trace.min()>0
        assert np.allclose(np.median(trace,axis=0),[row["wall_ms"],row["cpu_ms"]],rtol=0,atol=1e-10)
        assert row["plan"]==task and row["method"]==method
        assert row["err"]<1e-9 if row["source"]=="archive" else row["err"] is None
        row.update(MiB=row["payload"]/2**20,p25_ms=np.percentile(trace[:,0],25),p75_ms=np.percentile(trace[:,0],75))
        details.append(row)
        times[row["B"]] = row
    assert set(times)=={2,6,16}
    z = times[6]
    summary.append(dict(
        source=z["source"],plan=task,method=method,build_cpu=z["build_cpu"],init_cpu=z["init_cpu"],
        MiB=z["MiB"],init6_rss_delta_MiB=z["init6_rss_delta_MiB"],
        B2=times[2]["wall_ms"],B6=z["wall_ms"],B16=times[16]["wall_ms"],
        first_cpu_ms=1000*(z["build_cpu"]+z["init_cpu"])+z["cpu_ms"],
        cached_ms=1000*z["init_s"]+z["wall_ms"],p25_ms=z["p25_ms"],p75_ms=z["p75_ms"]))
assert len(summary)==len({(row["plan"],row["method"]) for row in summary})
save("timing/measurements.csv",details)
save("timing/costs.csv",summary)
errors = [row["err"] for row in details if row["err"] is not None]
if errors:
    print("Archived conditional probabilities checked",len(errors)*55*2,"maximum error",max(errors))
print("Plan and score combinations",len(summary))
print("See timing/costs.csv and timing/measurements.csv.")
