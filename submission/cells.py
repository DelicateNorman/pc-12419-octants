"""Independent cell test: clip octants with rationally oriented frames,
integrate spherical polygons, and rebuild five projective measurements."""

import numpy as np
from itertools import product

I = np.eye(2)
P = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def bloch(v):
    return np.einsum("i,ijk->jk", v, P)


def unit(v):
    return v / np.linalg.norm(v)


def frame(q):
    w, x, y, z = q
    a = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]], float)
    return np.eye(3) + 2 * (w * a + a @ a) / np.dot(q, q)


def cut(poly, h):
    out = []
    for p, q in zip(poly, poly[1:] + poly[:1]):
        x, y = p @ h, q @ h
        if x >= -1e-12:
            out.append(p)
        if (x > 1e-12 and y < -1e-12) or (y > 1e-12 and x < -1e-12):
            out.append(unit(abs(y) * p + abs(x) * q))
    return out


def moment(poly):
    c = unit(np.sum(poly, axis=0))
    total = 0
    vec = np.zeros(3)
    for p, q in zip(poly, poly[1:] + poly[:1]):
        normal = np.cross(p, q)
        total += 2 * np.arctan2(c @ normal, 1 + c @ p + c @ q + p @ q)
        s = np.linalg.norm(normal)
        if s > 1e-14:
            vec += 0.5 * normal * np.arctan2(s, p @ q) / s
    return abs(total) / (4 * np.pi), vec * np.sign(total) / (4 * np.pi), c


def areas(frames):
    regions = [
        [v * r for v, r in zip(signs, frames[0])]
        for signs in product([-1, 1], repeat=3)
    ]
    for h in np.vstack(frames[1:]):
        regions = [
            p for poly in regions for r in [h, -h] if len(p := cut(poly, r)) >= 3
        ]
    return [moment(p) for p in regions if moment(p)[0] > 1e-12]


def test(frames):
    k = len(frames)
    cells = areas(frames)
    assert abs(sum(a for a, _, _ in cells) - 1) < 1e-11
    R = 3 * k * k - 5 * k + 3
    delta = 1 / (8 * R)
    for F in frames:
        for sign in product([-1, 1], repeat=3):
            sub = [a for a, v, z in cells if np.all((F @ z) * sign > 0)]
            assert len(sub) <= R and abs(sum(sub) - 0.125) < 1e-11
            assert sum(a * a for a in sub) >= delta / 8 - 1e-12
    # Tetrahedral POVMs. For matching parity, mix exact match with uniform.
    # For opposite parity, omit the antipodal corner.
    corners = np.array([s for s in product([-1, 1], repeat=3) if np.prod(s) == 1])

    def response(s):
        l = (2 * np.sqrt(3) - 1) / 3
        if np.prod(s) == 1:
            return (1 - l) / 4 + l * (corners @ s == 3)
        return (corners @ s == 1) / 3

    J = np.zeros((4,) * k + (2, 2), complex)
    d = np.zeros((k, 4))
    for a, v, z in cells:
        assert np.linalg.norm(v) <= a * (1 - a) + 1e-12
        g = (a - a * a) * I + bloch(v)
        r = np.array([response(np.sign(F @ z)) for F in frames])
        w = np.array(1.0)
        for row in r:
            w = np.multiply.outer(w, row)
        J += w[..., None, None] * g
        d += a * a * r
    d -= delta / 4
    b = sum(a * a for a, v, z in cells) - delta
    assert b > 0 and d.min() >= -1e-12
    if len(cells) > 100:
        assert np.ptp(d) > 1e-7
    for key in product(range(4), repeat=k):
        J[key] += b * np.prod(d[np.arange(k), key] / b) * I
    J /= 1 - delta
    assert np.linalg.eigvalsh(J).min() >= -1e-11
    worst = 0
    for i, F in enumerate(frames):
        for j in range(4):
            target = I / 4 + bloch(unit(corners[j] @ F)) / (8 * (1 - delta))
            got = J.take(j, i).reshape(-1, 2, 2).sum(axis=0)
            worst = max(worst, np.linalg.norm(target - got))
    assert worst < 1e-11
    print(
        "cells", len(cells), "R", R, "scalar excess positive, all margins < 1e-11 error"
    )


F = [
    frame(q)
    for q in [(1, 0, 0, 0), (13, 2, 3, 5), (7, 4, 6, 9), (31, 1, 1, 2), (11, 7, 9, 1)]
]
test(F)
test(F[:2] * 2 + [F[0]])
test(F[:1] * 5)
