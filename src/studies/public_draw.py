"""Draw shared noise for the one-row and 128-row count designs."""

from pathlib import Path
import os, time, json, hashlib, shutil
import numpy as np
import opendp.prelude as dp
import importlib.metadata as md

dp.enable_features("contrib")
profiles = {}
for line in (Path(os.environ["OUT"]) / "input" / "profiles.cfg").read_text().splitlines():
    key, n, *ms = line.split()
    assert int(n) == len(ms)
    profiles[key] = np.array(ms, dtype=np.int64)
assert md.version("opendp") == "0.16.0"
f = Path("public")
f.mkdir(exist_ok=True)
reuse = os.environ.get("WIDTH_INPUTS")
print("OpenDP", md.version("opendp"), flush=True)
for ix, key in enumerate(["Retail_product", "Click_date", "Click_date-category"]):
    m = profiles[key]
    G = len(m)
    M = int(m[0])
    assert (2 * m - 1 > M).all() and (m >= 128).all()
    for arm in (0, 1):
        scale = 2 * (2 * M - 1 if arm else M)
        draws = dp.m.make_laplace(
            dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(scale)
        )
        N = (4096 if ix else 8192) // (1 if arm == 0 else 4)
        B = 96
        seed = 8509827 + 2 * ix + arm
        rng = np.random.default_rng(seed)
        prefix = f / (key + "-" + str(arm))
        if reuse:
            # Reuse the input draws and recompute scores for both widths.
            source = Path(reuse) / "public" / prefix.name
            meta = json.loads(source.with_suffix(".json").read_text())
            expected = dict(
                key=key,
                G=G,
                N=N,
                B=B,
                scale=scale,
                arm=arm,
                seed=seed,
                capacities=m.tolist(),
                OpenDP=md.version("opendp"),
            )
            assert all(meta[k] == v for k, v in expected.items()), source
            binary = source.with_suffix(".bin")
            assert binary.stat().st_size == 10 * N * B * G
            assert hashlib.sha256(binary.read_bytes()).hexdigest() == meta["sha256"]
            for suffix in (".bin", ".json"):
                shutil.copyfile(source.with_suffix(suffix), prefix.with_suffix(suffix))
            print("Verified and reused", source, flush=True)
            continue
        start = time.perf_counter()
        with prefix.with_suffix(".bin").open("xb") as out:
            for i in range(0, N, 64):
                z = np.empty((64, B, G), dtype=[("y", "<i8"), ("b", "u1"), ("j", "u1")])
                z["b"] = rng.integers(0, 2, z.shape, dtype=np.uint8)
                z["j"] = z["b"] + rng.binomial(127, 0.5, z.shape)
                z["y"] = np.array(draws([0] * z.size), dtype=np.int64).reshape(z.shape)
                z.tofile(out)
        info = dict(
            key=key,
            G=G,
            N=N,
            B=B,
            scale=scale,
            arm=arm,
            seed=seed,
            capacities=m.tolist(),
            seconds=time.perf_counter() - start,
            OpenDP=md.version("opendp"),
            sha256=hashlib.sha256(prefix.with_suffix(".bin").read_bytes()).hexdigest(),
        )
        prefix.with_suffix(".json").write_text(json.dumps(info) + "\n")
        print(info, flush=True)
