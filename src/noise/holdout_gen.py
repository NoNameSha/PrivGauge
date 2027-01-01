import os
from settings_holdout import *
import opendp.prelude as dp
import importlib.metadata as md, multiprocessing as mp

dp.enable_features("contrib")
assert md.version("opendp") == "0.16.0"


def draw(key, arm):
    path = getfile(key, arm)
    stamp = path.with_suffix(".json")
    if stamp.exists():
        assert digest(path) == json.loads(stamp.read_text())["hash"]
        return
    st = time.monotonic()
    m = base(key)
    G = len(m)
    assert G == D[key]["groups"] and m[-1] * 2 - 1 > m[0]
    seed = sample_seed(key)
    shape = (N, B, G)
    info = dict(key=key, arm=arm, shape=shape, seed=seed)
    if arm == "mask":
        g = np.random.default_rng(seed)
        x = g.binomial(K, 0.5, size=shape).astype(np.uint8)
    elif arm == "jitter":
        w = int(2 * m.max())
        x = np.random.default_rng(seed + 100).integers(-w, w + 1, size=shape, dtype=np.int32)
    else:
        x = np.empty(shape, dtype=np.int32)
        sg = scales(key, arm)
        info["scales"] = sg.tolist()

        def gen(s):
            return dp.m.make_laplace(
                dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(s)
            )

        def release(d, n):
            v = np.asarray(d([0] * n), np.int64)
            assert v.min() > -(2**31) and v.max() < 2**31
            return v

        if arm in ["group", "groupnull"]:
            # In groups with identical mechanisms, reuse exactly the same draws across designs.
            anchor = np.load(
                getfile(key, "1000" if arm == "group" else "globalnull"), mmap_mode="r"
            )
            for j, s in enumerate(sg):
                if s == sg[0]:
                    x[:, :, j] = anchor[:, :, j]
                else:
                    d = gen(s)
                    for l in range(0, N, 1024):
                        x[l : l + 1024, :, j] = release(d, 1024 * B).reshape(1024, B)
        else:
            assert sg.min() == sg.max()
            d = gen(sg[0])
            for l in range(0, N, 64):
                x[l : l + 64] = release(d, 64 * B * G).reshape(64, B, G)
    np.save(path, x)
    info.update(hash=digest(path), elapsed=round(time.monotonic() - st, 3))
    stamp.write_text(json.dumps(info, indent=2) + "\n")
    print(time.strftime("%T"), key, arm, info["elapsed"], info["hash"][:10], flush=True)


def work(key, arms):
    for arm in arms:
        draw(key, arm)


if __name__ == "__main__":
    for key in keys:
        work(key, ["mask", "jitter"])
    jobs = [
        ("Retail_product", ["1000", "group"]),
        ("Retail_product", ["1250", "1500"]),
        ("Retail_product", ["globalnull", "groupnull"]),
        ("Click_date", ["1000", "group", "1250", "1500"]),
        ("Beijing_station", ["1000", "group", "1250", "1500"]),
        ("Retail_product", ["750", "1125"]),
        ("Beijing_station", ["globalnull", "groupnull", "750", "1125"]),
        ("Click_date", ["globalnull", "groupnull", "750", "1125"]),
        ("Retail_product", ["875", "1375", "1750"]),
        ("Click_date", ["875", "1375", "1750"]),
        ("Beijing_station", ["875", "1375", "1750"]),
    ]
    assert sorted((k, a) for k, arms in jobs for a in arms) == sorted(
        (k, a) for k in keys for a in levels
    )
    with mp.get_context("spawn").Pool(min(4, int(os.environ.get("JOBS", "1")))) as p:
        p.starmap(work, jobs, chunksize=1)
    print("GENERATION COMPLETE", flush=True)
