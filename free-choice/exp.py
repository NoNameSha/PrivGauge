"""Retail input search using public rows and simulated pilot reports."""

from native_service import Design, measure, catalog, G, md
import numpy as np, json, os, time, sys, duckdb, hashlib, math, itertools as it
from collections import Counter
from pathlib import Path
from scipy.special import rel_entr
from scipy.stats import t
import scores, study, having
import native_service

hour = catalog / "hours.json"
buyer = catalog / "retail_ids.json"
ops = ["count", "distinct", "having"]
names = ["PrivGauge", "Adaptive"]
K = 6
H = 16
P = 3072
N = 32768
A = 0.05
E = 0.5
target = 0.8
assert G == 8


def seed(*s):
    return scores.seed("pg138-free-1:" + "-".join(map(str, s)))


def read(p):
    return json.loads(Path(p).read_text())


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def save(p, s):
    with open(p, "x") as f:
        json.dump(s, f, sort_keys=True, indent=1)


def candidates(g):
    # The same identifiers, width limit and stable order for both algorithms.
    base = g["anchors"]
    raw = sorted(g["paired"] + g["new"])
    assert len(base) == len({v for r, v in base}) == 10 and len(raw) == 12
    assert len({r for r, v in base + raw}) == len(base + raw)
    assert not ({v for r, v in base} & {v for r, v in raw})
    seen = Counter()
    rep = {}
    for k in range(1, K + 1):
        for rows in it.combinations(raw, k):
            c = Counter(v for r, v in rows)
            sig = tuple(sorted(c.values(), reverse=True))
            assert max(sig) <= 2
            seen[sig] += 1
            if sig not in rep:
                rep[sig] = sorted(rows, key=lambda r: (-c[r[1]], r[1], r[0]))
    return rep, seen


def label(op, k, p):
    return "%s_%s_%s" % (op, k, p)


def create():
    cat = read(buyer)
    hours = read(hour)["retail"]
    assert len(cat) == len(hours) == G
    menus = [candidates(g) for g in cat]
    sigs = set.intersection(*(set(r[0]) for r in menus))
    out = {}
    counts = {}
    for op in ops:
        if op == "distinct":
            for sig in sorted(sigs):
                k = sum(sig)
                p = sig.count(2)
                key = label(op, k, p)
                counts[key] = [v[1][sig] for v in menus]
                out[key] = [[g["anchors"], m[0][sig]] for g, m in zip(cat, menus)]
        else:
            for k in range(1, K + 1):
                key = label(op, k, 0)
                out[key] = []
                counts[key] = []
                for _, ids in hours:
                    assert len(ids) == 16
                    # All k-subsets have the same law for a count. Use their first representative.
                    rows = sorted([i, 1] for i in ids)
                    out[key].append([rows[k:], rows[:k]])
                    counts[key].append(math.comb(len(ids), k))
    for key, groups in out.items():
        ids = [r for a, c in groups for r, v in a + c]
        assert len(ids) == len(set(ids)), (key, "ID conflict")
    meta = dict(
        N=N,
        pilot=P,
        H=H,
        alpha=A,
        eta=E,
        target=target,
        file_hash={
            str(p): sha(p)
            for p in (
                buyer,
                hour,
                Path(__file__),
                Path(scores.__file__),
                Path(study.__file__),
                Path(having.__file__),
                Path(scores.__file__).with_name("general.so"),
                Path(native_service.__file__),
            )
        },
        versions={k: md.version(k) for k in ["opendp", "duckdb", "numpy", "scipy"]},
        counts=counts,
        protocol="Same canonical order. Each group uses the same (width, profile); methods search independently. Freeze smallest simultaneous KL-feasible (B,G*k,k), break remaining ties by profile label. Both strategies get the same simulated tables, masks, noise and budget. Count uses Nested. Distinct with repeats uses WN. Adaptive has its own wrapper search. Reuse service reports on identical choices. Fixed k=6 restriction and reference layouts are predeclared diagnostics.",
    )
    save("meta.json", meta)
    save("menu.json", out)
    print("menu", list(out), meta["versions"])


def split(key):
    op, k, p = key.split("_")
    return op, int(k), int(p)


def qbuild(key):
    op, k, p = split(key)
    rows = read("menu.json")[key]
    q = Design.__new__(Design)
    q.op = op
    q.k = k
    q.d = 1
    q.name = key
    q.expr = "count(distinct v)" if op == "distinct" else "count(*)"
    q.db = duckdb.connect(
        ":memory:", config={"threads": 1, "temp_directory": os.environ["TMPDIR"]}
    )
    q.db.execute("create table t(g int,rid bigint,v bigint,j int)")
    batch = []
    for g, (base, cand) in enumerate(rows):
        assert len(cand) == k
        if op == "distinct":
            assert len(set(v for r, v in cand)) == k - p
            assert all(cand[i][1] == cand[i + 1][1] for i in range(0, 2 * p, 2))
        for i, (r, v) in enumerate(base + cand):
            batch.append((g, int(r), int(v), max(-1, i - len(base))))
    q.db.executemany("insert into t values(?,?,?,?)", batch)
    bits = np.arange(1 << k)
    q.tab = q.query(np.repeat(bits[:, None], G, axis=1))
    q.base = q.tab[0].copy()
    assert np.all(q.base == (10 if op == "distinct" else 16 - k))
    mu = sum(((bits >> (2 * i)) & 3) > 0 for i in range(p)) + sum(
        (bits >> i) & 1 for i in range(2 * p, k)
    )
    assert np.all(q.tab - q.base == mu[:, None])
    assert max(int(np.abs(q.tab - q.tab[bits ^ (1 << i)]).max()) for i in range(k)) == 1
    if p:
        sizes = [2] * p + ([k - 2 * p] if k > 2 * p else [])
        states = list(it.product(*(range(n + 1) for n in sizes)))
        C = np.array([sum(z > 0 for z in s[:p]) + sum(s[p:]) for s in states])
        mult = np.array(
            [math.prod(math.comb(n, t) for n, t in zip(sizes, z)) for z in states]
        )
        path = Path("tmp") / (key + ".grid")
        if not path.exists():
            study.grid(path, sizes, states, mult, C, 1.0, E, G)
        q.grid = path
    return q


def records(q, idx, arm, n, b, pilot):
    op, k, p = split(q.name)
    rng = np.random.default_rng(seed("pilot" if pilot else "fresh", q.name, idx, arm))
    x = rng.integers(0, 2, (n, b, G, k), dtype=np.uint8)
    m = x @ (1 << np.arange(k))
    z = q.tab[m, np.arange(G)]
    if pilot:
        prob = -np.expm1(-1.0)
        y = z + rng.geometric(prob, z.shape) - rng.geometric(prob, z.shape)
    else:
        obs = q.query(m)
        assert np.array_equal(obs, z)
        y = measure(obs, arm)
    if op == "having":
        y = np.where(y < 15, -9999, y)
    return x, y


def score(q, x, y, tag):
    op, k, p = split(q.name)
    sd = seed(q.name, tag)
    if p:
        r = scores.evaluate(q.grid, True, E, 1.0, sd, y - q.base, x)
        return r[:, :, [0, 3]]
    t = 15 if op == "having" else 0
    L, _ = having.law(k, q.base, t)
    code = np.where((y < t) & (t > 0), 0, 1 + np.clip(y - q.base, 0, k))
    return scores.run(L, x, code, sd, E)[:, :, [0, 2]]


def keypilot(key):
    start = time.time()
    q = qbuild(key)
    x, y = records(q, 0, 1, P, H, True)
    q.db.close()
    rates = score(q, x, y, "pilot").mean(0)
    save("pilot/" + key + ".json", rates.tolist())
    print("pilot", key, rates[5], round(time.time() - start, 1), flush=True)


def limit(p, n, m, upper=False):
    if upper:
        return 1 - limit(1 - p, n, m)
    lo, hi = 0.0, float(p)
    for _ in range(50):
        mid = (lo + hi) / 2
        if n * (rel_entr(p, mid) + rel_entr(1 - p, 1 - mid)) > math.log(m / 0.05):
            lo = mid
        else:
            hi = mid
    return lo


def freeze():
    menu = sorted(read("menu.json"))
    allrates = {key: np.array(read("pilot/" + key + ".json")) for key in menu}
    ans = {}
    for op in ops + ["distinct6"]:
        keys = [
            k
            for k in menu
            if split(k)[0] == op or (op == "distinct6" and k.startswith("distinct_6_"))
        ]
        nm = 2 * H * len(keys)

        def run(j, m):
            candidates = []
            for key in keys:
                k = split(key)[1]
                for b, p in enumerate(allrates[key][:, j], 1):
                    if p < target:
                        continue
                    L = limit(float(p), P, m)
                    if L >= target:
                        candidates.append((b, G * k, k, key, p, L))
            return min(candidates, default=None)

        ans[op] = {name: run(j, nm) for j, name in enumerate(names)}
        print(
            "freeze",
            op,
            ans[op],
            "globally",
            [run(j, 2 * H * len(menu)) for j in range(2)],
        )
    save("frozen.json", ans)
    if any(z is None for row in ans.values() for z in row.values()):
        raise SystemExit(
            "No qualified plan for at least one comparison. Check frozen.json."
        )
    requests = sorted(
        {z[3] for row in ans.values() for z in row.values()}
        | {"count_1_0", "having_6_0", "distinct_6_3", "distinct_6_0"}
    )
    save("targets.json", requests)
    print("selected + diagnostics", requests)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "menu":
        create()
    if cmd == "pilot":
        keypilot(sys.argv[2])
    if cmd == "freeze":
        freeze()
