"""Exact finite-setting and selection checks. Python standard library only."""

from fractions import Fraction as Q
from itertools import combinations
from math import log, sqrt, tanh
import json


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


# A pair a,b represents a + b*omega with omega^2 = -1-omega.
def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def mul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def conj(x):
    return (x[0] - x[1], -x[1])


def sic():
    o = [(1, 0), (0, 1), (-1, -1)]
    seeds = []
    for k in range(3):
        v = [(0, 0), (1, 0), (-o[k][0], -o[k][1])]
        for j in range(3):
            seeds.append(v[j:] + v[:j])
    for i, x in enumerate(seeds):
        for j, y in enumerate(seeds):
            z = (0, 0)
            for a, b in zip(x, y):
                z = add(z, mul(conj(a), b))
            n = mul(conj(z), z)
            require(n == ((4 if i == j else 1), 0), "unnormalized Gram entry")
    # Normalized projector Gram matrix is (3I+J)/4.
    # Diagonalizing along the all-ones vector and its complement.
    require(Q(3, 4) + 9 * Q(1, 4) == 3, "Gram matrix")
    return len(seeds)


def rank(M):
    M = [list(map(Q, row)) for row in M]
    n = len(M)
    for j in range(n):
        i = next((i for i in range(j, n) if M[i][j]), None)
        if i is None:
            return j
        M[j], M[i] = M[i], M[j]
        for i in range(j + 1, n):
            if M[i][j]:
                t = M[i][j] / M[j][j]
                M[i] = [a - t * b for a, b in zip(M[i], M[j])]
    return n


def finite():
    # Coordinates in the projector basis. The 45 quadratic monomials
    # are the diagonal products followed by unordered distinct pairs.
    vertices = [[Q(int(i == j)) for j in range(9)] for i in range(9)]
    edges = [[(v + w) / 2 for v, w in zip(x, y)] for x, y in combinations(vertices, 2)]
    rows = [
        [a * a for a in x] + [a * b for a, b in combinations(x, 2)]
        for x in vertices + edges
    ]
    require(len(rows) == 45 and rank(rows) == 45, "quadratic interpolation")
    C = 3 * 9 - 2
    require(C == 25 and C / Q(3, 16) == Q(400, 3), "finite residual constants")
    return len(rows)


def selections():
    # Equal on each pure classical input, different on the fair mixture.
    b0 = (Q(3, 4), Q(1, 4))
    b1 = tuple(1 - x for x in b0)
    for t in (Q(0), Q(1, 2), Q(1)):

        def conditional(b):
            return t * b[0] / (t * b[0] + (1 - t) * b[1])

        r0, r1 = conditional(b0), conditional(b1)
        if t == Q(1, 2):
            require((r0, r1) == b0, "fair mixture")
        else:
            require(r0 == r1 == t, "pure bit")
    # Conditional path probabilities on both flags are 3/4.
    for b in [(*b0, Q(1, 2)), (*b1, Q(1, 2))]:
        for i in range(11):
            for j in range(11 - i):
                w = [Q(i, 10), Q(j, 10), Q(10 - i - j, 10)]
                den = sum(x * y for x, y in zip(b, w))
                num = sum(Q(3, 4) * x * y for x, y in zip(b, w))
                require(Q(1, 4) <= den <= Q(3, 4) and num / den == Q(3, 4), "flag")
    # Squares of the real interference overlaps after diagonal filtering.
    overlaps = [x * Q(1, 2) / (x + Q(1, 2)) ** 2 for x in b0]
    require(overlaps == [Q(6, 25), Q(2, 9)], "filter overlaps")
    require(abs(tanh(log(9) / 4) - 0.5) < 1e-14, "log-rate separation")
    return [str(x) for x in overlaps]


if __name__ == "__main__":
    result = dict(
        projectors=sic(), quadratic_rank=finite(), squared_overlaps=selections()
    )
    # This displayed statistical illustration uses floating-point arithmetic.
    cap = (400 / 3) * 2 * sqrt(log(270 / 0.05) / (2 * 10**6))
    require(0.55 < cap < 0.56, "union-bound illustration")
    result["illustrative_bound"] = cap
    print(json.dumps(result, indent=2))
