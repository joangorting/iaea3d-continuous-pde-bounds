"""Exact rational endpoint and quantitative shift verifier. Inputs are regenerated in the scratch tree."""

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


def cross_keys():
    weights = sorted({i * j for i in (1, 3, 5) for j in (1, 3, 5)})
    for q, t in ((4, 4), (4, 5), (5, 5)):
        for w in weights:
            yield q, t, w


def accepted(index, matrix, law, pins):
    a = index.decode().split()
    need(len(a) == 25 and a[:3] == ["index", "A", "reserved"], "index-schema")
    k, g = map(int, a[3:5])
    need(k == 1021, "k0")
    need(g == law, "gamma")
    need(a[5:7] == ["3", "4"], "index-mesh")
    need(a[7] == source, "index-source")
    need(
        a[8:19] == "34272 67968 6084 56052 468 484611 7752 4338 7752 36 81".split(),
        "index-counts",
    )
    need(a[19:23] == ["83904", "770205", "89012", "89013"], "inertia")
    need(int(a[23]) > 0 and int(a[24]) == 8216, "pivot-or-front")
    head, body = matrix.split(b"\n", 1)
    need(
        head
        == f"matrix A reserved {k} {g} 3 4 {source} 34272 67968 6084 56052 468 484611 7752 4338 7752 36 81".encode(),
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


def cross_rows(raw, k, g, gp, n, pins):
    lines = raw.decode().splitlines()
    need(len(lines) >= 3, "cross-schema")
    a = lines[0].split()
    need(len(a) == 7 and a[:2] == ["cross", "A"], "cross-schema")
    need(a[2:6] == list(map(str, [k, g, gp, n])), "cross-binding")
    need(a[6] == source, "cross-source")
    z = n * n
    need(lines[1] == f"counts {646 * z} {482 * z}", "cross-counts")
    need(lines[-1] == "end", "cross-footer")
    table = {}
    for line in lines[2:-1]:
        p = line.split()
        need(len(p) == 7 and p[0] == "row", "cross-row-schema")
        key = tuple(map(int, p[1:4]))
        need(key not in table, "cross-duplicate")
        table[key] = list(map(int, p[4:]))
    expected = list(cross_keys())
    for key in expected:
        need(key in table, "cross-robin")
    need(list(table) == expected, "cross-row-order")
    need(sha(raw) == pins[f"Across.{n}"], "cross-digest")
    den = (36 << 36) ** 2
    vals = [Q(0), Q(0), Q(0)]
    for (q, t, w), v in table.items():
        area = Q(200 if t == 4 else 100, n * n)
        for j in range(3):
            vals[j] += area * v[j] / (den * w)
    return vals[0], vals[1], vals[2]


def sqrtup(x):
    need(x >= 0, "radicand")
    return Q(isqrt(int(10**80 * x)) + 1, 10**40)


def evaluate(n, C, G, K, rows_data):
    W = 216 << 36
    T = 10**14
    c = Q(C, 10**10)
    gamma = Q(G, 10000)
    H = Q(2000, n**3)
    Z = 20 * n * 30 * 360
    E = [Q(0)] * 6
    robin_sq = [Q(0)] * 4
    mass = [Q(0)] * 2
    grad = [Q(0)] * 4
    div = [Q(0)] * 4
    combo = {9: [Q(0), Q(0)], 10: [Q(0), Q(0)]}
    for q, t, w, *v in rows_data:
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
            area_factor = Q(n, 10 * (t - 3))
            co = [gamma * area_factor] * 4 + [0, 0]
            for j in range(4):
                robin_sq[j] += H * v[j] * area_factor / (W**2 * w)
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
    rg, pg, tg, vg = map(sqrtup, grad)
    rd, pd, td, vd = map(sqrtup, div)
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
    R_res = sqrtup(rg**2 + (rd + Q("2.76") * (tg / 2 + td)) ** 2)
    P_res = sqrtup(pg**2 + (pd + 2 * (vg / 2 + vd)) ** 2)
    Lx = sqrtup(Ax - Q(".03") * mass[0] ** 2 / 6018000)
    Lp = sqrtup(Ap - Q(".03") * mass[1] ** 2 / 6018000)
    summary = {
        "c": c,
        "Ax": Ax,
        "Ap": Ap,
        "R": R_res,
        "P": P_res,
        "Lx": Lx,
        "Lp": Lp,
        "robin_x2": robin_sq[0],
        "robin_p2": robin_sq[1],
    }
    return [G, n, K, C, *ticks, m, *proof], summary


def evaluate_shift(k, g, gp, row4, sum4, row5, sum5, cross_vals):
    uv_q, u2_q, v2_q = cross_vals
    need(u2_q == sum5["robin_x2"] and v2_q == sum4["robin_p2"], "cross-self")
    S = 10**16
    floor_s = lambda x: x.numerator * S // x.denominator
    ceil_s = lambda x: -((-x.numerator * S) // x.denominator)
    k0_q = Q(k, 1000)
    g_q, gp_q = Q(g, 10000), Q(gp, 10000)
    k_lo_i, k_hi_i = row4[4], row4[5]
    kp_lo_i, kp_hi_i = row5[4], row5[5]
    k_lo, k_hi = Q(k_lo_i, 10**10), Q(k_hi_i, 10**10)
    kp_lo, kp_hi = Q(kp_lo_i, 10**10), Q(kp_hi_i, 10**10)
    need(k_lo > k0_q and kp_lo > k0_q and gp > g, "shift-order")
    dk = max(sum4["c"] - k_lo, k_hi - sum4["c"])
    dkp = max(sum5["c"] - kp_lo, kp_hi - sum5["c"])
    P_tot = ceil_s(sum4["P"] + dk * sum4["Lp"])
    R_tot = ceil_s(sum5["R"] + dkp * sum5["Lx"])
    Ap_sqrt = ceil_s(sqrtup(sum4["Ap"]))
    Ax_sqrt = ceil_s(sqrtup(sum5["Ax"]))
    ep_A = ceil_s(Q(P_tot, S) / (k_lo - k0_q))
    ex_A = ceil_s(Q(R_tot, S) / (kp_lo - k0_q))
    rp = ceil_s(Q(P_tot, S) * sqrtup(Q(1) / (4 * (k_lo - k0_q) * k0_q * g_q)))
    rx = ceil_s(Q(R_tot, S) * sqrtup(Q(1) / (4 * (kp_lo - k0_q) * k0_q * gp_q)))
    u2 = ceil_s(u2_q)
    v2 = ceil_s(v2_q)
    uv = floor_s(uv_q)
    w_num = 9 * v2 * S * S - 24 * rp * uv * S + 16 * rp * rp * u2
    need(w_num > 0, "shift-radicand")
    w = ceil_s(sqrtup(Q(w_num, S**3)))
    fast_num = (
        24 * uv * S * S
        - rp * (16 * u2 * S + 16 * rx * rx + 9 * S * S)
        - 8 * rx * w * S
    )
    need(fast_num > 0, "shift-positive")
    fast_lb = fast_num // (24 * S * S)
    denom_ub = ((Ax_sqrt + ex_A) * (Ap_sqrt + ep_A) + S - 1) // S
    need(fast_lb > 0 and denom_ub > 0, "shift-positive")
    shift_num = (gp - g) * kp_lo_i * fast_lb
    shift_den = denom_ub * 100
    shift_tick = (shift_num - 1) // shift_den
    # Explicit exact-integer consistency checks matching Enclosure.lean
    need(P_tot * 10**10 <= ep_A * (k_lo_i - k * 10**7), "shift-energy")
    need(R_tot * 10**10 <= ex_A * (kp_lo_i - k * 10**7), "shift-energy")
    need(P_tot * P_tot * 10**17 <= 4 * (k_lo_i - k * 10**7) * k * g * rp * rp, "shift-trace")
    need(R_tot * R_tot * 10**17 <= 4 * (kp_lo_i - k * 10**7) * k * gp * rx * rx, "shift-trace")
    need(w_num <= w * w * S, "shift-radicand")
    need(24 * fast_lb * S * S <= fast_num, "shift-positive")
    need((Ax_sqrt + ex_A) * (Ap_sqrt + ep_A) <= denom_ub * S, "shift-denom")
    need(shift_tick * shift_den < shift_num <= (shift_tick + 1) * shift_den, "shift-tick")
    need(shift_tick > 1500000, "shift-threshold")
    return [
        "shift",
        k,
        g,
        gp,
        k_lo_i,
        kp_lo_i,
        shift_tick,
        P_tot,
        R_tot,
        Ap_sqrt,
        Ax_sqrt,
        ep_A,
        ex_A,
        rp,
        rx,
        u2,
        v2,
        uv,
        w,
        fast_lb,
        denom_ub,
    ]


def check_source(blob):
    need(sha(blob) == source, "source")


def main(root):
    check_source(Path("SOURCE.md").read_bytes())
    pins = {
        name: d for d, name in map(str.split, Path("a/pins").read_text().splitlines())
    }
    fine_rows = {}
    fine_sums = {}
    for law in (4692, 5000):
        file = lambda ext: (root / f"A{law}.{ext}").read_bytes()
        k, g = accepted(file("idx"), file("mat"), law, pins)
        for n in (8, 16):
            C, table = rows(file(n), k, g, n, pins)
            result, summary = evaluate(n, C, g, k, table)
            width = result[5] - result[4]
            if n == 8:
                coarse = width
            else:
                need(coarse >= 12 * width, "shrink")
                fine_rows[law] = result
                fine_sums[law] = summary
            print(*result)
    cross_vals = cross_rows(
        (root / "Across.16").read_bytes(), 1021, 4692, 5000, 16, pins
    )
    shift_row = evaluate_shift(
        1021,
        4692,
        5000,
        fine_rows[4692],
        fine_sums[4692],
        fine_rows[5000],
        fine_sums[5000],
        cross_vals,
    )
    print(*shift_row)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
