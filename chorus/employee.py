"""Recreate Table 9 employee studies in isolated H2 databases."""
import ctypes as ct
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.special import kl_div
from scipy.stats import beta
import common
import score
from statistics_check import rates, gain

JAVA = [os.environ["JAVA"], "-Xmx1g", "-XX:ActiveProcessorCount=2",
        "-Djava.io.tmpdir="+os.environ["TMPDIR"], "-cp", os.environ["CHORUS_RUN_CP"]]
ARMS = ("study", "control")
LO, HI = .5, 101/51
SMOKE = sys.argv[1] == "smoke"


def collect(folder, bits, groups, runner):
    """Check the mask and position on every output row before scoring."""
    folder.mkdir()
    wires = b"".join(row.tobytes() + b"\n" for row in (48 + bits))
    if runner[0] == "EqualRows":
        (folder / "plan.txt").write_bytes(wires)
        wires = b""
    with (folder / "driver.log").open("wb") as log:
        subprocess.run(JAVA + runner + [str(folder)], input=wires, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    records = pd.read_csv(folder / "records.csv", header=None, float_precision="round_trip", dtype={1:str})
    assert records.shape == (len(bits), 5 + groups)
    assert np.array_equal(records[0], np.arange(len(bits)))
    observed = np.frombuffer("".join(records[1]).encode(), np.uint8).reshape(bits.shape)
    assert np.array_equal(observed, 48 + bits)
    assert (folder / "done.txt").exists()
    y = records.iloc[:, 5:].to_numpy(dtype=float)
    assert np.isfinite(y).all()
    return y


def employee():
    rows, bounds = [], []
    for j, task in enumerate(("pair", "one", "many")):
        width = 128 if task == "many" else 1
        for arm in ARMS:
            pair = task == "pair"
            n = (8192 if arm == "study" else 4096) if pair else 4096
            size = 2048 if pair else 1024
            if SMOKE:
                n = size = 2
            parts = []
            for shard in range(n // size):
                rng = np.random.default_rng(5314200 + 100*j + shard)
                if pair:
                    x = (np.array([[0, 1]], np.uint8) ^
                         rng.integers(2, size=(size, 1), dtype=np.uint8)).reshape(-1, 1)
                else:
                    x = rng.integers(2, size=(5*size, width), dtype=np.uint8)
                y = collect(Path(f"{task}-{arm}-{shard}"), x, 128,
                            ["EqualRows", "domain", arm, task])[:, :width]
                parts.append((x, y))
            x, y = [np.concatenate(p) for p in zip(*parts)]
            if pair:
                h0, h1 = (int(np.sum(y[x[:, 0] == v, 0] >= HI)) for v in (0, 1))
                low = beta.ppf(.01/12, h1, n-h1+1) if h1 else 0.
                high = beta.isf(.01/12, h0+1, n-h0) if h0 < n else 1.
                bounds.append((arm, n, h0, h1, np.log(low/high) if low else -np.inf))
                continue
            x, y = x.reshape(n,5,width), y.reshape(n,5,width)
            nested = common.nested(np.tile([LO, HI], (width, 1)), y, x)[0]
            alt = score.abstention(LO, HI, y, x == 1)
            if not SMOKE:
                rows.append([task, arm, n, *rates(nested[:, -1],48),
                             *rates(alt[:, -1],48), *gain(nested[:, -1]-alt[:, -1],24)])
    if not SMOKE:
        pd.DataFrame(bounds, columns="arm per_side low_hits high_hits lower".split()).to_csv(
            "employee_pair.csv", index=False)
        cols = "task arm trials nested n_lo n_hi abstention a_lo a_hi gain g_lo g_hi".split()
        pd.DataFrame(rows, columns=cols).to_csv("employee_five.csv", index=False)


def crossings(obs):
    """Simultaneous KL limits. Preserve open ends for budgets never attained."""
    p = obs.mean(0)
    low = np.zeros_like(p)
    high = np.ones_like(p)
    left, right = p.copy(), p.copy()
    def outside(z):
        return len(obs)*(kl_div(p,z)+kl_div(1-p,1-z)) > np.log(2*8960/.05)
    for _ in range(64):
        a, b = (low+left)/2, (high+right)/2
        low, left = np.where(outside(a),a,low), np.where(outside(a),left,a)
        high, right = np.where(outside(b),b,high), np.where(outside(b),right,b)
    def first(v):
        hits = np.flatnonzero(v >= .8)
        return int(hits[0])+1 if len(hits) else f">{len(p)}"
    return first(p), first(high), first(low), p.max()


def multirow():
    lib = ct.CDLL(str(Path("blocks.so").resolve()))
    f = lib.weight_eval
    f.argtypes, f.restype = [ct.c_int]*3 + [ct.c_void_p]*3, None
    rows = []
    for g in (1,4):
        for k in (1,4,16):
            for arm in ARMS:
                n, b, parts = (2, 4, 1) if SMOKE else (128, 512//g, 32)
                results = []
                for shard in range(parts):
                    rng = np.random.default_rng(9511000 + 1000*g + shard)
                    masks = rng.integers(2,size=(n,b,g,16),dtype=np.uint8)[:,:,:,:k]
                    x = np.ascontiguousarray(masks.sum(-1,dtype=np.uint8))
                    raw = collect(Path(f"blocks-{g}-{k}-{arm}-{shard}"),
                                  masks.reshape(n*b,g*k), g, ["GroupedRows",str(g),str(k),arm])
                    y = np.ascontiguousarray(raw.reshape(n,b,g))
                    out = np.empty((n,b*g,2))
                    f(n,k,b*g,y.ctypes.data,x.ctypes.data,out.ctypes.data)
                    z = out[:,g-1::g,:]
                    assert np.isfinite(z).all() and z.min() >= 0 and z.max() <= 1
                    centers = 8+(16-k+np.arange(k+1))*(151/102)
                    ref = common.nested(np.tile(centers,(g,1)), y, x)[0]
                    np.testing.assert_allclose(z[:,:,0],ref,atol=1e-9,rtol=0)
                    results.append(z)
                for i, method in enumerate(("Nested","One interval")):
                    rows.append((g,k,arm,method,n*parts,*crossings(np.concatenate(results)[:,:,i])))
    if not SMOKE:
        pd.DataFrame(rows,columns="groups k arm method trials B80 low high peak_rate".split()).to_csv(
            "multirow.csv",index=False)


if SMOKE:
    score.common = common
    for label, design in json.loads(Path("design.json").read_text()).items():
        for arm in ARMS:
            score.epsilon(Path("."),label,arm,design)
            for mode in ("one","many"):
                score.audits(Path("."),label,mode+"-"+arm,design)
    employee()
    multirow()
    print("PASS: Table 9 input, release and scoring checks. No power estimates.")
elif sys.argv[1] == "employee":
    employee()
elif sys.argv[1] == "multirow":
    multirow()
