"""Exact rational endpoint verifier. Inputs are regenerated in the scratch tree."""

import hashlib, sys
from pathlib import Path
from math import isqrt
from fractions import Fraction as Q

source = "d51684349e1fa0bf3e7945a547bc17b80a407a157fd77e66df440e000aef1d9e"


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(x):
    return hashlib.sha256(x).hexdigest()


def keys():
    transverse = {i * j for i in (1, 3, 5) for j in (1, 3, 5)}
    for q in range(1, 6):
        for t in range(11):
            weights = transverse
            if t == 0:
                weights = {0} if q < 4 else set()
            if t == 1:
                weights = {a * b for a in transverse for b in (1, 3, 5)}
            if (t == 4 and q != 4) or (t == 5 and q < 4):
                weights = set()
            if t == 6:
                weights = {1}
            if t in (7, 9, 10):
                weights = {a * b for a in transverse for b in (1, 3, 5, 7)}
            if t == 8:
                weights = transverse | {2 * a for a in transverse}
            for w in sorted(weights):
                yield q, t, w


def accepted(index, matrix, law, pins):
    a = index.decode().split()
    need(len(a) == 24 and a[:2] == ["index", "A"], "index-schema")
    k, g = map(int, a[2:4])
    need(k == 1021, "k0")
    need(g == law, "gamma")
    need(a[4:6] == ["3", "4"], "index-mesh")
    need(a[6] == source, "index-source")
    need(
        a[7:18] == "34272 67968 6084 56052 468 484611 7752 4338 7752 36 81".split(),
        "index-counts",
    )
    need(a[18:22] == ["83904", "770205", "89012", "89013"], "inertia")
    need(int(a[22]) > 0 and int(a[23]) == 8216, "pivot-or-front")
    head, body = matrix.split(b"\n", 1)
    need(
        head
        == f"matrix A {k} {g} 3 4 {source} 34272 67968 6084 56052 468 484611 7752 4338 7752 36 81".encode(),
        "matrix-header",
    )
    need(len(body) == 148120, "matrix-size")
    need(sha(matrix) == pins[f"A{g}.mat"], "matrix-digest")
    need(sha(index) == pins[f"A{g}.idx"], "pivot-digest")
    return k, g


def rows(raw, k, g, n, pins):
    lines = raw.decode().splitlines()
    a = lines[0].split()
    need(len(a) == 7 and a[:2] == ["residual", "A"], "residual-schema")
    need(a[2:5] == list(map(str, [k, g, n])), "residual-binding")
    need(a[-1] == source, "residual-source")
    C = int(a[5])
    need(10**10 < C < 11 * 10**9, "centre")
    z = n * n
    expected = [v * z * n for v in (952, 1888, 169, 1557, 13)] + [
        3 * 4579 * n * z - 887 * z,
        646 * z,
        482 * z,
        646 * z,
        4 * z,
        9 * z,
    ]
    need(lines[1] == "counts " + " ".join(map(str, expected)), "counts")
    need(lines[-1] == "end", "footer")
    table = {}
    for line in lines[2:-1]:
        p = line.split()
        need(len(p) == 10 and p[0] == "row", "row-schema")
        key = tuple(map(int, p[1:4]))
        need(key not in table, "duplicate")
        table[key] = list(map(int, p[4:]))
    for q, t, w in keys():
        need((q, t, w) in table, "robin" if t in (4, 5) else "zone-row")
    need(list(table) == list(keys()), "row-order")
    need(sha(raw) == pins[f"A{g}.{n}"], "residual-digest")
    return C, [(*key, *v) for key, v in table.items()]


def sqrtup(x):
    need(x >= 0, "radicand")
    return Q(isqrt(int(10**80 * x)) + 1, 10**40)


def evaluate(n, C, G, K, rows):
    W = 216 << 36
    T = 10**14
    c = Q(C, 10**10)
    gamma = Q(G, 10000)
    H = Q(2000, n**3)
    Z = 20 * n * 30 * 360
    E = [Q(0)] * 6
    mass = [Q(0)] * 2
    grad = [Q(0)] * 4
    div = [Q(0)] * 4
    combo = {9: [Q(0), Q(0)], 10: [Q(0), Q(0)]}
    for q, t, w, *v in rows:
        d1, d2 = (Q("1.5"), Q(".4")) if q < 4 else (Q(2), Q(".3"))
        a = Q(3 if q < 4 else 4, 100)
        b = Q([0, 80, 85, 130, 10, 55][q], 1000)
        s, f = (Q(".02"), Q(".135")) if q < 4 else (Q(".04"), Q(0))
        if t == 0:
            for j in range(2):
                mass[j] += H * v[j] / W
            continue
        if t == 6:
            for j in range(4):
                div[j] += H * v[j] * 2**96 / ((20 * W * T) ** 2 * [a, b][j // 2])
            continue
        if t in combo:
            combo[t][0] += H * v[0] * 2**132 / (w * (Z * W * T) ** 2 * d1)
            combo[t][1] += H * v[1] * 2**142 / (w * (27 * Z * W * T) ** 2 * d2)
            continue
        if t == 7:
            for j in range(4):
                grad[j] += H * v[j] * 2**132 / (w * (Z * W * T) ** 2 * [d1, d2][j // 2])
            continue
        if t == 1:
            co = [a, a, a, b, s, f]
        elif t in (4, 5):
            co = [gamma * Q(n, 10 * (t - 3))] * 4 + [0, 0]
        else:
            if t == 8:
                z = 2 if w % 2 == 0 else 1
                w //= z
                mult = Q(12 * n * n, 100 * z * z)
            else:
                mult = Q(4 * n * n, 100 * (t - 1) ** 2)
            co = [d1 * mult] * 3 + [d2 * mult, 0, 0]
        for j in range(6):
            E[j] += H * v[j] * co[j] / (W**2 * w)
    Ax, Ap, M, B, sxq, fyp = E
    h = c * M + B - sxq - fyp
    need(min(mass) > 0 and M > 0, "moments")
    g = c - Q(K, 1000)
    t, v = [sqrtup(grad[i] + div[i]) for i in (2, 3)]
    rd, pd, td, vd = map(sqrtup, div)
    vg = sqrtup(grad[3])
    scale = 10**16
    tick = 10**6
    floor = lambda x: x.numerator * scale // x.denominator
    gap = floor(g)
    m = floor(M)
    ticks = []
    proof = []
    for sign in (-1, 1):
        fast, therm = combo[9 if sign == 1 else 10]
        fuel = Q("2.76") * (sqrtup(therm) / 2 + td + Q(4, 27) * vd)
        refl = 2 * (vg / 2 + vd)
        N = sqrtup(fast + (rd + pd + sqrtup(fuel**2 + refl**2)) ** 2)
        L = sqrtup(
            Ax
            + Ap
            + 2 * sign * M
            - Q(".03") * (mass[0] + sign * mass[1]) ** 2 / 6018000
        )
        u, l, b = -floor(-N), -floor(-L), floor(sign * h - t * v)

        def margin(i):
            d = i * tick
            return (
                4 * scale * (gap + sign * d) * (d * m + b * scale)
                - (u * scale + d * l) ** 2
            )

        if sign > 0:
            need(
                4 * m * scale > l * l and 4 * (gap * m + b * scale) > 2 * u * l,
                "upper-ray",
            )
        lo, hi = 0, gap // (2 * tick)
        need(margin(lo) <= 0 < margin(hi), "bracket")
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if margin(mid) > 0:
                hi = mid
            else:
                lo = mid
        need(0 < hi * tick < gap and margin(hi) > 0 >= margin(hi - 1), "sign")
        ticks.append(C + sign * hi)
        proof.extend((b, u, l))
    return [G, n, K, C, *ticks, m, *proof]


def check_source(blob):
    need(sha(blob)==source,"source")


def main(root):
    check_source(Path("SOURCE.md").read_bytes())
    pins = {
        name: d for d, name in map(str.split, Path("a/pins").read_text().splitlines())
    }
    for law in (4692, 5000):
        file = lambda ext: (root / f"A{law}.{ext}").read_bytes()
        k, g = accepted(file("idx"), file("mat"), law, pins)
        for n in (8, 16):
            C, table = rows(file(n), k, g, n, pins)
            result = evaluate(n, C, g, k, table)
            width = result[5] - result[4]
            if n == 8:
                coarse = width
            else:
                need(coarse >= 12 * width, "shrink")
            print(*result)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
