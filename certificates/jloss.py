"""Deterministic construction of the comparison channels in Appendix A.10.

Each step uses decimal arithmetic with a fixed rounding rule. Feasibility
and every bound are checked independently over the rationals by verify.py.
"""
import csv
from decimal import Context, Decimal as D, ROUND_HALF_EVEN, localcontext
from pathlib import Path
import sys

from verify import DEN, STATES, MULTIPLICITY, EDGES

N = 3 * len(STATES)
ONE = D(1)
ZERO = D(0)


def solve(matrix, rhs):
    """Solve a symmetric positive definite system by elimination in index order."""
    for col in range(N):
        row = matrix[col]
        pivot = row[col]
        if pivot <= 0:
            raise ArithmeticError("Nonpositive Newton pivot")
        for i in range(col + 1, N):
            if not row[i]:
                continue
            scale = row[i] / pivot
            rhs[i] -= scale * rhs[col]
            for j in range(i, N):
                if row[j]:
                    matrix[i][j] -= scale * row[j]
    for i in reversed(range(N)):
        row = matrix[i]
        rhs[i] = (rhs[i] - sum(row[j] * rhs[j] for j in range(i+1, N))) / row[i]
    return rhs


def affine(y, terms):
    """Eliminate the last bin in each row using the normalization equality."""
    if y < 3:
        return ZERO, [(3 * i + y, a) for i, a in terms]
    return sum(a for _, a in terms), [(3 * i + j, -a) for i, a in terms for j in range(3)]


def model(h):
    decay = (-ONE).exp()
    ratio = (D(h) / 100).exp() - D("1e-5")
    weights, forms = [], []
    for j in range(7):
        rows = [(i, D(MULTIPLICITY[i]) / 64) for i, (a, b) in enumerate(STATES)
                if a + 2 * b == j]
        for y in range(4):
            mass = sum(w * decay ** abs(y-sum(STATES[i])) for i, w in rows)
            weights.append(mass * (1-decay if 0 < y < 3 else ONE) / (1+decay))
            forms.append(affine(y, rows))
    # A positive slack in every directed edge also implies positive entries.
    for i, j in EDGES:
        for y in range(4):
            forms.append(affine(y, [(j, ratio), (i, -ONE)]))
    return weights, forms


def dot(row, x):
    return sum(a * x[i] for i, a in row)


def newton(forms, weights, x):
    # Minimize -sum w log f for the pooled probabilities and DP slacks f.
    vals = [c + dot(row, x) for c, row in forms]
    if min(vals) <= 0:
        raise ArithmeticError("Outside the barrier")
    H, g = [[ZERO] * N for _ in range(N)], [ZERO] * N
    for (_, row), w, v in zip(forms, weights, vals):
        slope, curve = w / v, w / (v*v)
        for i, a in row:
            g[i] += slope * a
            tmp = curve * a
            for j, b in row:
                if j >= i:
                    H[i][j] += tmp * b
    step = solve(H, g)
    rates = [dot(row, step) / v for (_, row), v in zip(forms, vals)]
    nums = [w * r for w, r in zip(weights, rates)]
    if sum(nums) <= D("1e-21"):
        return True
    # Maximize along the step using a monotone derivative on the feasible ray.
    high = min([ONE] + [-D(".99")/r for r in rates if r < 0])
    def deriv(t):
        return sum(n / (ONE + t*r) for n, r in zip(nums, rates))
    if deriv(high) < 0:
        low = ZERO
        for _ in range(12):
            mid = (low + high) / 2
            if deriv(mid) < 0:
                high = mid
            else:
                low = mid
        high = (low + high) / 2
    for i in range(N):
        x[i] += high * step[i]
    return False


def construct(h):
    target, forms = model(h)
    x = [D(".25")] * N
    for power in range(2, 12):
        weights = target + [D(10) ** (-power)] * (len(forms) - len(target))
        for _ in range(100):
            if newton(forms, weights, x):
                break
        else:
            raise ArithmeticError(f"Iteration limit at level {h}/100")
    result = []
    for i in range(0, N, 3):
        row = [int((DEN * v).to_integral_value()) for v in x[i:i+3]]
        result.extend(row + [DEN - sum(row)])
    return h, *result


def generate(path):
    with localcontext(Context(prec=42, rounding=ROUND_HALF_EVEN)):
        with path.open("x", encoding="ascii", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            for h in range(2, 101, 2):
                writer.writerow(construct(h))
                out.flush()


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
