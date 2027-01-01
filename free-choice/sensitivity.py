"""Additional simulation sensitivity only. Never reselect the submitted designs."""

from exp import *

R = 12


def run(key):
    q = qbuild(key)
    q.db.close()
    out = []
    for i in range(1, R + 1):
        x, y = records(q, i, 1, P, H, True)
        r = score(q, x, y, "extra" + str(i)).mean(0)
        out.append(r.tolist())
    save("sensitivity/" + key + ".json", out)
    print("repeat", key, "done")


def summarize():
    other = {}
    keys = sorted(read("menu.json"))
    for op in ops + ["distinct6"]:
        a = [
            k
            for k in keys
            if k.startswith(op + "_")
            or op == "distinct6"
            and k.startswith("distinct_6_")
        ]
        out = {}
        curves = np.array([read("sensitivity/" + k + ".json") for k in a])
        yes = (curves >= target) & (
            P * (rel_entr(curves, target) + rel_entr(1 - curves, 1 - target))
            >= math.log(2 * H * len(a) / 0.05)
        )
        for j, name in enumerate(names):
            decisions = []
            for i in range(R):
                options = [
                    (int(b) + 1, split(a[l])[1], a[l])
                    for l, b in zip(*np.where(yes[:, i, :, j]))
                ]
                decisions.append(min(options, default=None))
            print(op, name, dict(Counter(decisions)))
            out[name] = decisions
        other[op] = out
    save("sensitivity.json", other)


if __name__ == "__main__":
    if sys.argv[1] == "summarize":
        summarize()
    else:
        run(sys.argv[1])
