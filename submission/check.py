"""Algebraic checks, then rational four-setting parent with nonuniform outcomes."""

from fractions import Fraction as Q
from itertools import product
from math import prod, isqrt
import sympy as S

r, m = S.symbols("r m")
P = m + (r**2 - m**2) / (2 * m) - (r**2 - m**2) ** 2 / (2 * m * (4 + m) ** 2)
assert (
    S.factor(P - r - (r - m) ** 2 * (4 - r) * (4 + r + 2 * m) / (2 * m * (4 + m) ** 2))
    == 0
)
M = S.sqrt(34) / 3
W = S.Poly(P.subs(m, M), r)
bound = S.simplify(W.nth(0) + 4 * W.nth(2) + S.Rational(56, 3) * W.nth(4))
assert S.simplify(bound - (4 + 18 * S.sqrt(34)) / 55) == 0
assert 1 / bound > S.Rational(50478, 100000) > S.Rational(54, 107)
print("certificate", bound, "reciprocal", S.N(1 / bound, 14))
# Moment extremizer for the scalar inequality only
assert (54 * M**2 + 16) / 55 == 4 and (54 * M**4 + 256) / 55 == S.Rational(56, 3)


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def plus(*vecs):
    return tuple(map(sum, zip(*vecs)))


def scale(x, v):
    return tuple(x * y for y in v)


O = (0, 0, 0)
# Rotations of a non-antipodal, weighted three-outcome measurement.
# Use a 3-4-5 direction to keep each Bloch norm exactly one.
base = [
    (Q(3, 12), (1, 0, 0)),
    (Q(4, 12), (0, 1, 0)),
    (Q(5, 12), (-Q(3, 5), -Q(4, 5), 0)),
]
laws = [[(p, n[i:] + n[:i]) for p, n in base] for i in range(3)]
axis = (Q(1, 3), Q(2, 3), -Q(2, 3))
laws.append([(Q(1, 2), axis), (Q(1, 2), scale(-1, axis))])
for row in laws:
    assert sum(p for p, n in row) == 1 and plus(*(scale(p, n) for p, n in row)) == O
    assert all(dot(n, n) == 1 for p, n in row)
eta = Q(50478, 100000)
g = {}
for key in product(*(range(len(row)) for row in laws)):
    data = [row[a] for row, a in zip(laws, key)]
    p = prod(w for w, n in data)
    v = plus(*(n for w, n in data))
    square = dot(v, v)
    step = 10**9
    mag = Q(isqrt(int(square * step**2)) + 1, step)
    assert mag**2 >= square
    g[key] = (p * eta * mag, scale(p * eta, v), square, p)

b = 1 - sum(val[0] for val in g.values())
D = {}
assert b > 0
for i, row in enumerate(laws):
    for a, (p, n) in enumerate(row):
        members = [val for key, val in g.items() if key[i] == a]
        D[i, a] = p - sum(val[0] for val in members)
        assert D[i, a] >= 0
        assert sum(val[2] * val[3] for val in members) == 4 * p
        assert sum((val[2] - 4) ** 2 * val[3] for val in members) >= Q(8, 3) * p
    assert sum(D[i, a] for a in range(len(row))) == b
parent = {
    key: (w + prod(D[i, a] for i, a in enumerate(key)) / b**3, v)
    for key, (w, v, s, p) in g.items()
}
assert all(w >= 0 and w * w >= dot(v, v) for w, v in parent.values())
for i, row in enumerate(laws):
    for a, (p, n) in enumerate(row):
        sub = [pair for key, pair in parent.items() if key[i] == a]
        assert sum(w for w, v in sub) == p
        assert plus(*(v for w, v in sub)) == scale(p * eta, n)
print(
    len(parent), "rational effects, all 11 margins and conditional moment checks passed"
)
