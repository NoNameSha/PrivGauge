import numpy as np, hashlib, json, time, sys, os
from pathlib import Path

N = 4096
B = 128
K = 128
EPS = 0.5
ALPHA = 0.05
D = json.loads(Path("catalog.json").read_text())
keys = ["Retail_product", "Click_date", "Beijing_station"]


def base(key):
    return np.asarray(D[key]["capacities"], np.int64)


def scales(key, arm):
    m = base(key)
    if arm == "group":
        return m * 2.0
    if arm == "groupnull":
        return m * 4.0 - 2
    if arm == "globalnull":
        return np.full(len(m), 4.0 * m.max() - 2)
    return np.full(len(m), float(arm) * m.max() * 2 / 1000)


levels = [
    "750",
    "875",
    "1000",
    "1125",
    "1250",
    "1375",
    "1500",
    "1750",
    "globalnull",
    "group",
    "groupnull",
]
order = [
    "1000",
    "group",
    "1250",
    "1500",
    "750",
    "globalnull",
    "groupnull",
    "1125",
    "1375",
    "875",
    "1750",
]


def digest(f):
    h = hashlib.sha256()
    with open(f, "rb") as g:
        while x := g.read(2**20):
            h.update(x)
    return h.hexdigest()


def getfile(key, tag):
    return Path("confirm_draws") / (key + "-" + tag + ".npy")


def sample_seed(key):
    return 9392501 + keys.index(key)
