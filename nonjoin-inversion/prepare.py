"""Prepare time-independent inputs for full-grid inversion."""
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import time

import numpy as np
from weighted import Pricer

LEVELS = range(2, 111, 2)
PLANS = ("retail_repeat_paired", "click_repeat_paired", "retail_having",
         "click_having", "retail_many", "click_many", "retail_sum")
N, B, G = 22, 16, 8
OUT = Path("timing")


def seed(label):
    return int.from_bytes(hashlib.sha256(label.encode()).digest()[:6], "big")


def pairs():
    states = list(itertools.product(range(3), repeat=3))
    freq = [math.prod(math.comb(2, i) for i in z) for z in states]
    centers = np.array([sum(i > 0 for i in z) for z in states])
    header = "3 2 2 2\n" + "".join(f"{c} {sum(z)} {m}\n" for c,z,m in zip(centers,states,freq))
    return states, freq, centers, header


def build(archive, task):
    """Compute only the WN grid. Equal groups share each solve."""
    states, freq, centers, header = pairs()
    (OUT/f"{task}.cache").write_text(header*G)
    traces = []
    with (OUT/f"{task}-WN.cache").open("wb") as combined:
        for h in LEVELS:
            tmp = OUT/f"{task}.part"
            start = time.process_time_ns()
            solver = Pricer([2,2,2], states, freq, h/100.)
            lines = ["4"]
            for y in np.linspace(0, 3, 4):
                weights = np.array(freq)*np.exp(-np.abs(centers-y))
                layers = list(solver.layers(weights/weights.sum(), 6))
                lines.append(str(len(layers)))
                for score, cap, inc in layers:
                    lines.append(" ".join(map(str, [score, cap, *inc])))
            tmp.write_text((header+"\n".join(lines)+"\n")*G)
            traces.append((time.process_time_ns()-start)/1e9)
            raw = tmp.read_bytes()
            combined.write(raw)
            if archive:
                original = iter((archive/"grids"/f"{task}_{h:03}.grid").read_text().splitlines())
                current = iter(raw.decode().splitlines())

                def verify():
                    row = next(original)
                    assert next(current) == row, (task, h)
                    return row

                for _ in range(G):
                    for _ in range(1+len(states)):
                        verify()
                    for _ in range(int(verify())):
                        for _ in range(int(verify())):
                            verify()
                    # Archived files also contain a pooled LP control.
                    for _ in range(int(next(original))):
                        for _ in range(int(next(original))):
                            next(original)
                assert list(original) == list(current) == []
    (OUT/f"{task}-WN.build").write_text(json.dumps(traces))


def categories(y, having):
    k = 12
    arg = np.arange(-1,k+41)[None,:]-np.arange(k+1)[:,None]
    r = np.exp(-1.)
    pmf = np.exp(-np.abs(arg[:,:k+2]))
    cdf = np.where(arg<0,np.exp(arg)/(1+r),1-np.exp(-arg-1)/(1+r))
    lik = np.tile(np.concatenate([pmf,cdf],axis=1)[None,:,:],(G,1,1))
    code = np.clip(y,0,k)+1
    if having:
        code = np.where(y>=6,code,5+1+k+2)
    return code, lik


def archived(task, source):
    stem = task.replace("_having","_many")
    with np.load(source/(stem+".npz")) as saved:
        y = saved["fault"][:N,:B]
        if task.endswith("_paired"):
            return saved["fault_mask"][:N,:B], y, None
        j = saved["fault_j"][:N]
        rng = np.random.default_rng(seed(task+"fault"))
        x = rng.permuted(np.broadcast_to(np.arange(12),(*j.shape,12)),axis=-1)<j[...,None]
        assert np.array_equal(x.sum(-1),j)
        if task=="retail_sum":
            return x[:,:B], y, saved["train"]
        return x[:,:B], *categories(y, task.endswith("_having"))


def fresh(task, source):
    """New controlled measurements from an equivalent public plan."""
    paired = task.endswith("_paired")
    k = 6 if paired else 12
    stem = task.replace("_having","_many")
    rng = np.random.default_rng(seed("public-"+stem))
    x = rng.integers(0,2,(N,B,G,k),dtype=np.uint8)

    def noise(shape, scale):
        p = -np.expm1(-1./scale)
        return rng.geometric(p,shape)-rng.geometric(p,shape)

    if task=="retail_sum":
        groups = json.loads((source/"retail_sum.json").read_text())["groups"]
        anchors = np.array([[v for _,v in z["anchors"]] for z in groups])
        prices = np.array([[v for _,v in z["candidates"]] for z in groups])
        assert anchors.shape==(G,20) and np.all((anchors>0)&(anchors<1000))
        assert prices.shape==(G,k) and np.all(prices==1000)
        trials = 16384
        def bucket(y):
            return np.clip(np.rint(y/250.),0,48).astype(int)
        lik = np.empty((G,k+1,49))
        for group in range(G):
            for j in range(k+1):
                yy = bucket(j*1000+noise(trials,1000))
                lik[group,j] = (np.bincount(yy,minlength=49)+.5)/(trials+49*.5)
        exact = anchors.sum(1)+(prices*x).sum(-1)
        return x, bucket(exact+noise(exact.shape,1000)-anchors.sum(1)), lik
    groups = json.loads((source/(task.split("_")[0]+"_ids.json")).read_text())
    assert len(groups)==G
    for row in groups:
        fixed = {uid for _,uid in row["anchors"]}
        assert len(fixed)==len(row["anchors"])==10
        if paired:
            ids = [uid for _,uid in row["paired"]]
            assert len(ids)==6 and ids[::2]==ids[1::2] and len(set(ids))==3 and not fixed.intersection(ids)
        else:
            assert len(row["many"])==k
    # All counts are centered on ten fixed buyers or rows.
    if paired:
        u = x.reshape(N,B,G,3,2).any(-1).sum(-1)
        return x, u+noise(u.shape,1.), None
    y = x.sum(-1,dtype=np.int64)+noise((N,B,G),1.)
    return x, *categories(y, task.endswith("_having"))


def prepare(task, source, archive):
    x,y,lik = archived(task,source) if archive else fresh(task,source)
    k = x.shape[-1]
    assert x.shape==(N,B,G,k) and y.shape==(N,B,G) and np.isin(x,[0,1]).all()
    paired = lik is None
    if paired:
        build(archive,task)
        bins = 0
    else:
        bins = lik.shape[-1]
        assert lik.shape==(G,k+1,bins) and np.isfinite(lik).all() and lik.min()>=0
        assert np.all((y>=0)&(y<bins))
        np.ascontiguousarray(np.maximum(lik.transpose(0,2,1),1e-15),np.float64).tofile(OUT/f"{task}.cache")
    methods = ["WN","Totals","Nested","Adaptive"] if paired else ["Nested","OneInterval","Adaptive"]
    budgets = [1,2,4,6,8,12,16]
    st = seed(task+"-shared")
    rates = []
    if archive:
        for h in LEVELS:
            with np.load(archive/"outputs"/f"first_{task}_{h:03}.npz") as saved:
                assert methods==saved["methods"].tolist() and budgets==saved["budgets"].tolist()
                assert st==saved["seed"] and abs(float(saved["eps"])-h/100)<1e-12
                rates.append(saved["r"][[0,2],:,:])
    meta = dict(k=k,g=G,paired=paired,seed=st,bins=bins,methods=methods,budgets=budgets,
                source="archive" if archive else "fresh")
    (OUT/f"{task}.json").write_text(json.dumps(meta))
    np.savez(OUT/f"{task}.npz",y=np.ascontiguousarray(y,np.int64),
             x=np.ascontiguousarray(x,np.uint8),rates=np.asarray(rates))
    return [f"{task} {m}" for m in methods if m in ("WN","Nested","Adaptive")]


if __name__ == "__main__":
    kind = os.environ["MODE"]
    if kind not in ("archive","fresh"):
        raise ValueError("MODE must be archive or fresh")
    source = Path(os.environ["ARTIFACTS" if kind=="archive" else "CATALOGUES"])
    archive = Path(os.environ["SQL"]) if kind=="archive" else None
    plans = os.environ.get("PLANS","").split() or PLANS
    assert set(plans)<=set(PLANS) and len(set(plans))==len(plans)
    jobs = []
    for task in plans:
        jobs.extend(prepare(task,source,archive))
    Path("jobs").write_text("\n".join(jobs)+"\n")
