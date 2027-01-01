"""Choose an idle logical CPU for a timing run and record it in placement.txt."""

import sys, os, pathlib, time

d = pathlib.Path(sys.argv[1])


def snap():
    res = {}
    for r in open("/proc/stat"):
        if r.startswith("cpu") and r[3].isdigit():
            f = r.split()
            v = list(map(int, f[1:9]))
            res[int(f[0][3:])] = sum(v), v[3]
    return res


a = snap()
time.sleep(1.25)
b = snap()
idle = {k: (b[k][1] - a[k][1]) / max(1, b[k][0] - a[k][0]) for k in a}
cpus = set(os.sched_getaffinity(0))


def sibling(k):
    return [
        int(i)
        for i in pathlib.Path(f"/sys/devices/system/cpu/cpu{k}/topology/thread_siblings_list")
        .read_text()
        .strip()
        .split(",")
        if i.isdigit()
    ]


def rating(k):
    sib = sibling(k)
    return (idle[k] + 0.65 * sum(idle[j] for j in sib if j != k), idle[k])


best = max([k for k in cpus if k > 1], key=rating)
with open(d / "placement.txt", "w") as out:
    print(
        "cpu",
        best,
        "sibling",
        sibling(best),
        "idle",
        round(idle[best], 3),
        "host load",
        os.getloadavg(),
        file=out,
    )
print(best)
