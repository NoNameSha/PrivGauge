from settings93 import *
import ctypes as ct
import multiprocessing as mp

lib = ct.CDLL(str(Path("cached93.so").resolve()))
lib.run_custom.argtypes = (
    [ct.c_int] * 4 + [ct.c_void_p] * 2 + [ct.c_int] + [ct.c_double] * 3 + [ct.c_void_p] * 3
)
lib.run_custom.restype = None
lib.point93.argtypes = [ct.c_double, ct.c_double, ct.c_int, ct.c_double]
lib.point93.restype = ct.c_double


def run(c, y, x, s, e=EPS, alpha=ALPHA, rule=0, rad=0):
    n, b, g = y.shape
    k = c.shape[1] - 1
    if k != 128:
        raise ValueError("Use compute93.run for widths other than 128.")
    assert x.shape == y.shape and c.shape == (g, k + 1) and s.shape == (g,)
    assert np.all((x >= 0) & (x <= k)) and min(s) > 0 and np.all(np.diff(c, axis=1) > 0)
    c = np.ascontiguousarray(c, np.float64)
    s = np.ascontiguousarray(s, np.float64)
    y = np.ascontiguousarray(y if rule else np.clip(y, c[:, 0], c[:, -1]), np.float64)
    x = np.ascontiguousarray(x, np.int32)
    out = np.zeros((n, b, 2))
    lib.run_custom(
        k,
        n,
        b,
        g,
        c.ctypes.data,
        s.ctypes.data,
        rule,
        rad,
        e,
        alpha,
        y.ctypes.data,
        x.ctypes.data,
        out.ctypes.data,
    )
    assert (
        np.isfinite(out).all()
        and out.min() >= 0
        and out.max() <= 1
        and np.all(out[:, :, 0] >= out[:, :, 1])
    )
    return out


def load(key, arm):
    return np.load(getfile(key, arm), mmap_mode="r")


def gen(key, arm, model, controls=False):
    if arm in ["rounded", "smooth"]:
        raw = "1000"
    else:
        raw = arm
    if controls:
        raw = "groupnull" if arm == "group" else "globalnull"
    s = scales(key, arm if model == "matched" and arm in levels else "1000")
    rule = 1 if arm == "rounded" else 2 if arm == "smooth" else 0
    rad = int(2 * max(base(key)))
    return raw, s, rule, rad


def data(key, arm, model, controls=False, n=N, b=B):
    m = base(key)
    c = (m[:, None] - K + np.arange(K + 1)) ** 2
    raw, s, rule, rad = gen(key, arm, model, controls)
    x = load(key, "mask")[:n, :b]
    z = load(key, raw)[:n, :b]
    jitter = load(key, "jitter")[:n, :b] if rule == 2 else None
    for i in range(0, n, 512):
        sl = slice(i, i + 512)
        y = (m - K + x[sl].astype(np.int64)) ** 2 + z[sl]
        if rule == 1:
            y = (y + rad) // (2 * rad) * (2 * rad)
        if rule == 2:
            y += jitter[sl]
        yield c, y, x[sl], s, (rule if model == "matched" else 0), rad


def title(key, arm, model, ctrl):
    return key + "-" + arm + "-" + model + ("-ctrl" if ctrl else "")


def jobs():
    sky = [
        "1000",
        "group",
        "1250",
        "1500",
        "750",
        "globalnull",
        "groupnull",
        "rounded",
        "smooth",
        "1125",
        "1375",
        "875",
        "1750",
    ]
    for a in sky:
        for k in keys:
            if k == "Beijing_station" and a in ("group", "groupnull"):
                continue
            yield k, a, "fixed", False
            if a not in ["1000", "globalnull", "groupnull"]:
                yield k, a, "matched", False
    for a in ["rounded", "smooth", "group", "1250", "1500", "750", "1125", "1375", "875", "1750"]:
        for k in keys:
            if k == "Beijing_station" and a == "group":
                continue
            if a in ["rounded", "smooth"]:
                yield k, a, "fixed", True
            yield k, a, "matched", True


def work(job):
    k, a, model, ctrl = job
    lib.reset_cache()
    name = title(*job)
    st = time.monotonic()
    dst = Path("cached") / (name + ".npz")
    staging = dst.with_suffix(".partial")
    out = np.concatenate([run(c, y, x, s, rule=r, rad=h) for c, y, x, s, r, h in data(*job)])
    assert out.shape == (N, B, 2)
    r = out[:, :, 0]
    d = out[:, :, 1].astype(np.uint8)
    with staging.open("wb") as stream:
        np.savez(stream, r=r, d=d)
    staging.rename(dst)
    p = r.mean(axis=0)
    cross = np.flatnonzero(p >= 0.8)
    print(
        time.strftime("%T"),
        name,
        "6/30/128",
        np.round(p[[5, 29, -1]] * 100, 3).tolist(),
        "first",
        int(cross[0] + 1) if len(cross) else ">128",
        "time",
        round(time.monotonic() - st, 1),
        flush=True,
    )
    lib.reset_cache()
    return name


def check():
    import common

    # Compare the first eight calls of 512 inclusion trials bit for bit.
    for key in keys:
        m = base(key)
        c = (m[:, None] - K + np.arange(K + 1)) ** 2
        old = Path("../inclusion")
        x = np.load(old / "draws" / key / "J.npy", mmap_mode="r")[:512, :8]
        z = np.load(old / "draws" / key / "fault.npy", mmap_mode="r")[:512, :8]
        y = (m - K + x.astype(np.int64)) ** 2 + z
        u = run(c, y, x, scales(key, "1000"))
        r, d = common.nested(c, y, x, 2 * m.max(), 0.5, 0.05)
        oldres = np.load(old / "scores" / key / "independent-fault.npz")
        for j, (a, b) in enumerate([(r, "r"), (d, "d")]):
            assert np.array_equal(u[:, :, j], a) and np.array_equal(a, oldres[b][:512, :8]), key
        print("scores agree", key, flush=True)
    for key in keys:
        m = base(key)
        for s in [2 * m[0], 4 * m[0] - 2]:
            h = 2 * m[0]
            for d in [-8 * h, -2 * h, -h, -h + 1, -1, 0, 1, h - 1, h, h + 1, 4 * h]:
                for f in [1, 2]:
                    u = lib.point93(d, s, f, h)
                    t = np.arange(d - h, d + h + 1 - int(f == 1))
                    v = np.exp(-np.abs(t) / s).sum() * np.tanh(0.5 / s)
                    assert abs(u / v - 1) < 5e-13, (u, v)
    print("transformed likelihood checks passed", flush=True)


def ready(job):
    k, a, model, ctrl = job
    raw, s, r, t = gen(*job)
    return all(getfile(k, j).with_suffix(".json").exists() for j in [raw, "mask", "jitter"])


def main(cores):
    todo = list(jobs())
    assert len(set(todo)) == len(todo)
    todo = [j for j in todo if not (Path("cached") / (title(*j) + ".npz")).exists()]
    print("remaining:", len(todo), flush=True)
    active = []
    start = time.monotonic()
    with mp.get_context("spawn").Pool(cores) as pool:
        while todo or active:
            for res in active[:]:
                if res.ready():
                    res.get()
                    active.remove(res)
            while len(active) < cores:
                j = next((f for f in todo if ready(f)), None)
                if j is None:
                    break
                active.append(pool.apply_async(work, (j,)))
                todo.remove(j)
            if time.monotonic() - start > 4 * 3600:
                raise RuntimeError(("waiting on missing files", todo))
            time.sleep(1)
    print("SCORING COMPLETE", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
    else:
        main(int(sys.argv[1]))
