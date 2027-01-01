"""Outward-rounded prefix and coin caps using integer arithmetic only."""

from math import comb
from pathlib import Path
import sys
from fractions import Fraction
from math import factorial

U, V = 1648721271, 10**9
K = 24
D = 1 << 24


def upward(a, b):
    return (a * D + b - 1) // b


def build(path):
    # Geometric remainder for the Taylor series of exp(1/2).
    upper = sum(Fraction(1, 2**j * factorial(j)) for j in range(17)) + Fraction(
        36, 35 * 2**17 * factorial(17)
    )
    assert upper < Fraction(U, V)
    matrix = [[0] * (K + 2) for _ in range(K + 2)]
    for v in range(K + 1):
        mass = [comb(K, j) * V ** abs(j - v) * U ** (K - abs(j - v)) for j in range(K + 1)]
        denominator = sum(mass)
        for l in range(v + 1):
            for r in range(v + 1, K + 2):
                matrix[l][r] = max(matrix[l][r], upward(sum(mass[l:r]), denominator))
    assert matrix[0][-1] == D
    with Path(path).open("w") as f:
        print(upward(U, U + V), file=f)
        for row in matrix:
            print(*row, file=f)


if __name__ == "__main__":
    build(sys.argv[1])
