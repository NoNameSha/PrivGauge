"""A single-call power envelope using the legal scale-two comparator."""

from decimal import Decimal, getcontext

getcontext().prec = 70
D = Decimal


def abs_sum(scale, groups=8, cutoff=40):
    # Nonnegative variables make every coefficient through cutoff exact
    # up to the rounding of the decimal operations. No renormalization.
    r = (-D(1) / D(scale)).exp()
    c = (1 - r) / (1 + r)
    z = [D(1)] + [D(0)] * cutoff
    for _ in range(groups):
        z = [
            sum(z[j] * c * (2 if j < i else 1) * r ** (i - j) for j in range(i + 1))
            for i in range(len(z))
        ]
    return z


p, q = abs_sum(1), abs_sum(2)
t = next(i for i in range(len(q)) if sum(q[: i + 1]) >= D("0.05"))
tie = (D("0.05") - sum(q[:t])) / q[t]
bound = sum(p[:t]) + tie * p[t]
assert 0 <= tie <= 1 and bound < D("0.8")
if __name__ == "__main__":
    print(
        "Groups",
        8,
        "critical value",
        t,
        "tie probability",
        tie,
        "one-call Neyman-Pearson upper bound",
        bound,
    )
