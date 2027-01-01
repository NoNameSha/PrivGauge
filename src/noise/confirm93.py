from settings_holdout import *
import ctypes as ct
import multiprocessing as mp
import fast93 as old
from fast93 import run

lib = ct.CDLL(str(Path("dual93.so").resolve()))
lib.run_custom.argtypes = old.lib.run_custom.argtypes
lib.run_custom.restype = None
agents = [
    "1000",
    "1250",
    "1500",
    "group",
    "1375",
    "globalnull",
    "groupnull",
    "rounded",
    "smooth",
    "1750",
    "750",
    "1125",
    "875",
    "roundednull",
    "smoothnull",
]


def generate(key, tag, pred, n=N, b=B):
    raw, kind = arm(tag)
    x = np.load(getfile(key, "mask"), mmap_mode="r")
    v = np.load(getfile(key, raw), mmap_mode="r")
    u = np.load(getfile(key, "jitter"), mmap_mode="r") if kind == "smooth" else None
    m = base(key)
    s = scales(key, pred)
    h = 2 * max(m)
    c = (m[:, None] - K + np.arange(K + 1)) ** 2
    for l in range(0, n, 512):
        sl = slice(l, min(l + 512, n))
        y = (m - K + x[sl, :b].astype(np.int64)) ** 2 + v[sl, :b]
        if kind == "rounded":
            y = (y + h) // (2 * h) * (2 * h)
        if kind == "smooth":
            y += u[sl, :b]
        yield c, y, x[sl, :b], s, h


def arm(tag):
    if tag in levels:
        return tag, "plain"
    return ("globalnull" if "null" in tag else "1000"), tag.replace("null", "")


def path(k, a, p):
    return Path("confirm_scores") / (k + "-" + a + "-" + p + ".npz")


def combinations():
    for tag in agents:
        for k in keys:
            if k == "Beijing_station" and tag in ("group", "groupnull"):
                continue
            for model in ("1000", "1500"):
                yield (k, tag, model)


def job(j):
    key, tag, pred = j
    dst = path(*j)
    start = time.monotonic()
    old.lib = lib
    lib.reset_cache()
    u = np.concatenate([run(c, y, x, s, rad=h) for c, y, x, s, h in generate(*j)])
    lib.reset_cache()
    assert u.shape == (N, B, 2)
    with dst.with_suffix(".partial").open("wb") as f:
        np.savez(f, r=u[:, :, 0], half=u[:, :, 1])
    dst.with_suffix(".partial").rename(dst)
    print(time.strftime("%T"), dst.stem, "done", round(time.monotonic() - start, 2), flush=True)


def check():
    from compute93 import run as normal

    old.lib = lib
    for k in keys:
        for tag in ("1000", "rounded", "smooth"):
            for pred in ("1000", "1500"):
                lib.reset_cache()
                c, y, x, s, h = next(generate(k, tag, pred, 24, 12))
                v = run(c, y, x, s, rad=h)
                for i, a in enumerate([0.05, 0.025]):
                    t = normal(c, y, x, s, alpha=a, rad=h)
                    assert np.array_equal(t[:, :, 0], v[:, :, i]), (k, tag, pred, a)
        print("dual-cutoff check", k, "OK", flush=True)
    print("DUAL CHECKS PASSED", flush=True)


def go(num):
    todo = [j for j in combinations() if not path(*j).exists()]
    active = []
    print("tasks", len(todo), "holdout size", N, flush=True)
    assert N == 4096 and sample_seed(keys[0]) == 9392501
    start = time.monotonic()
    with mp.get_context("spawn").Pool(num, maxtasksperchild=3) as pool:
        while todo or active:
            for task in active[:]:
                if task.ready():
                    task.get()
                    active.remove(task)
            while len(active) < num:
                j = next(
                    (x for x in todo if getfile(x[0], arm(x[1])[0]).with_suffix(".json").exists()),
                    None,
                )
                if j is None:
                    break
                active.append(pool.apply_async(job, (j,)))
                todo.remove(j)
            if time.monotonic() - start > 4 * 3600:
                raise RuntimeError(("incomplete", todo))
            time.sleep(1)
    print("HOLDOUT COMPLETE", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
    else:
        go(int(sys.argv[1]))
