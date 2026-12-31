"""29-coordinate local element form with scalar Schur reductions."""

import sys, hashlib, struct
from fractions import Fraction as Q
from math import prod
from pathlib import Path

law = sys.argv[1]
if law not in ["4692", "5000"]:
    raise ValueError("law")
K = Q(1021, 1000)
gamma = Q(int(law), 10000)
source = hashlib.sha256(Path("SOURCE.md").read_bytes()).hexdigest()
length = [Q(10, 3), Q(10, 3), Q(5)]


def zero():
    return [[Q(0) for _ in range(29)] for _ in range(29)]


def plus(A, u, v, m):
    for i, x in u.items():
        for j, y in v.items():
            A[i][j] += x * y * m


def cross(A, u, v, m):
    plus(A, u, v, m)
    plus(A, v, u, m)


def basis(i):
    return {i: 1}


def element(q, out):
    d1, d2, s, abs1, b, f = [
        Q(a, 1000)
        for a in (
            (1500, 400, 20, 10, [80, 85, 130][q - 1], 135)
            if q <= 3
            else (2000, 300, 40, 0, 10 if q == 4 else 55, 0)
        )
    ]
    a = s + abs1
    C, E = f / 5 + 5 * s / 4, f / 5 - 5 * s / 4
    dx, dy, eta = map(Q, (".0034", "0", ".001") if f else (".06", ".0149", ".04"))
    if (
        (K * a + dx) * (b + dy) < C * C
        or f * f > Q("2.76") ** 2 * a * b
        or s * s > 4 * a * b
    ):
        raise ValueError("reaction")
    A = zero()
    faces = [zero() for _ in range(6)]
    for i in range(8):
        for j in range(8):
            m = [Q(1, 6 if (i ^ j) >> l & 1 else 3) for l in range(3)]
            mass = prod(m)
            entry = -(b + E * E / eta) * mass
            for l, h in enumerate(length):
                area = mass / m[l]
                different = (i ^ j) >> l & 1
                entry += (1 if different else -1) * area * d2 / h**2
                if not different:
                    faces[2 * l + (i >> l & 1)][20 + i][20 + j] = -gamma * area / h
            A[20 + i][20 + j] = entry
    for axis in range(-1, 3):
        v = {
            20 + i: Q(1, 8) if axis < 0 else Q(2 * (i >> axis & 1) - 1, 24)
            for i in range(8)
        }
        mult = 1 if axis < 0 else 3
        u, w = (0, 10) if axis < 0 else (7 + axis, 17 + axis)
        cross(A, basis(u), basis(w), -mult * C)
        cross(A, basis(u), v, mult * E)
        plus(A, v, v, mult * E**2 / eta)
        A[u][u] += mult * K * a
        A[w][w] += mult * b
        if axis < 0:
            continue
        h = length[axis]
        for base, D, L, alpha in [(0, d1, dx + eta, K), (10, d2, dy, Q(1))]:
            i = base + 1 + 2 * axis
            r = D * alpha / h**2
            t = r - L / Q("9.869")
            if t <= 0:
                raise ValueError("loss")
            for vec, coeff in [
                ({i: -1, i + 1: 1}, r),
                ({i: 1, i + 1: 1, base: -2}, 3 * t),
                ({i: -1, i + 1: 1, base + 7 + axis: -6}, 5 * t),
            ]:
                plus(A, vec, vec, coeff)
            if base != 0:
                for s in range(2):
                    faces[2 * axis + s][i + s][i + s] = alpha * gamma / h
    if f:
        cross(A, basis(0), basis(28), Q(1, 400000))
    active = list(range(29))
    for p in (7, 8, 9, 17, 18, 19):
        active.remove(p)
        if A[p][p] <= 0:
            raise ValueError("moment")
        for i in active:
            if A[i][p]:
                for j in active:
                    A[i][j] -= A[i][p] * A[p][j] / A[p][p]
    for matrix in [A] + faces:
        for i in active:
            for j in active:
                x = matrix[i][j] * prod(length) * (1 << 41)
                out.write(
                    struct.pack("<q", x.numerator // x.denominator - 23 * (i == j))
                )


with open(sys.argv[2], "wb") as out:
    out.write(
        f"matrix B reserved 1021 {law} 3 4 {source} 34272 67968 6084 56052 468 484611 7752 4338 7752 36 81\n".encode()
    )
    for z in range(1, 6):
        element(z, out)
