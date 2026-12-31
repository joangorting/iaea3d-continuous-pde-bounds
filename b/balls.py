"""Outward Arb computation including residual sums, root isolation, and quantitative Robin shift."""

from pathlib import Path
from flint import ctx, arb
import hashlib, sys

ctx.prec = 256
S = 10**16
D = 10**10
SOURCE = "d51684349e1fa0bf3e7945a547bc17b80a407a157fd77e66df440e000aef1d9e"

COUNTS = {
    8: "counts 487424 966656 86528 797184 6656 6976576 41344 30848 41344 256 576",
    16: "counts 3899392 7733248 692224 6377472 53248 56039680 165376 123392 165376 1024 2304",
}

CROSS_COUNTS = {
    16: "counts 165376 123392",
}

USED_SLOTS = {
    0: 2,
    1: 6,
    2: 6,
    3: 6,
    4: 6,
    5: 6,
    6: 4,
    7: 4,
    8: 6,
    9: 2,
    10: 2,
}


def test(condition, tag):
    if not condition:
        raise ValueError(tag)


def check_source(blob):
    test(hashlib.sha256(blob).hexdigest() == SOURCE, "B-source")


def read(root, file):
    payload = (root / file).read_bytes()
    signature = hashlib.sha256(payload).hexdigest()
    test(f"{signature}  {file}" in Path("b/pins").read_text().splitlines(), "B-" + file)
    return payload


def floor(x):
    y = (x * S).floor().unique_fmpz()
    test(y is not None, "ambiguous")
    return int(y)


def ceil(x):
    y = (x * S).ceil().unique_fmpz()
    test(y is not None, "ambiguous")
    return int(y)


def expected_keys():
    """Prescribed canonical order of all 436 integration (zone, term_type, weight) keys."""
    face_weights = {
        (1 + 2 * a) * (1 + 2 * b) for a in (0, 1, 2) for b in (0, 1, 2)
    }
    cell_weights = {
        w * (1 + 2 * c) for w in face_weights for c in (0, 1, 2)
    }
    defect_weights = {
        w * (1 + 2 * d) for w in face_weights for d in (0, 1, 2, 3)
    }
    keys = []
    for zone in range(1, 6):
        by_type = {
            0: {0} if zone <= 3 else set(),
            1: cell_weights,
            2: face_weights,
            3: face_weights,
            4: face_weights if zone == 4 else set(),
            5: face_weights if zone >= 4 else set(),
            6: {1},
            7: defect_weights,
            8: face_weights | {2 * w for w in face_weights},
            9: defect_weights,
            10: defect_weights,
        }
        for term_type in range(11):
            for weight in sorted(by_type[term_type]):
                keys.append((zone, term_type, weight))
    return keys


def check_index(idx_raw, mat_raw, law, src):
    try:
        idx = idx_raw.decode("ascii").split()
    except UnicodeDecodeError:
        raise ValueError("B-binding")
    test(
        len(idx) == 25
        and idx[:3] == ["index", "B", "reserved"]
        and idx[3:5] == ["1021", str(law)]
        and idx[5:8] == ["3", "4", src],
        "B-binding",
    )
    test(
        idx[8:19]
        == "34272 67968 6084 56052 468 484611 7752 4338 7752 36 81".split(),
        "B-geometry",
    )
    test(
        idx[19:23] == ["83904", "770205", "89012", "89013"]
        and idx[24:] == ["8242"],
        "B-index",
    )
    try:
        border = int(idx[23])
    except ValueError:
        raise ValueError("B-border")
    test(border > 0, "B-border")
    test(b"\n" in mat_raw, "B-form")
    header, body = mat_raw.split(b"\n", 1)
    test(
        len(body) == 35 * 529 * 8
        and header
        == f"matrix B reserved 1021 {law} 3 4 {src} 34272 67968 6084 56052 468 484611 7752 4338 7752 36 81".encode(),
        "B-form",
    )
    return 1021, law


def check_cross(raw, k, g, gp, n, src):
    try:
        lines = raw.decode("ascii").splitlines()
    except UnicodeDecodeError:
        raise ValueError("B-cross-header")
    test(len(lines) >= 3, "B-cross-header")
    header, counts, *entries, end = lines
    parts = header.split()
    test(
        len(parts) == 7
        and parts[:2] == ["cross", "B"]
        and parts[2:6] == [str(k), str(g), str(gp), str(n)]
        and parts[6] == src
        and end == "end",
        "B-cross-header",
    )
    test(counts == CROSS_COUNTS.get(n), "B-cross-counts")
    acc = {}
    for entry in entries:
        row_parts = entry.split()
        test(len(row_parts) == 6 and row_parts[0] == "row", "B-cross-row-schema")
        try:
            z, kind = int(row_parts[1]), int(row_parts[2])
            vals = [int(x) for x in row_parts[3:]]
        except ValueError:
            raise ValueError("B-cross-row-schema")
        key = (z, kind)
        test(key not in acc, "B-cross-duplicate")
        acc[key] = vals
    expected = [(4, 4), (4, 5), (5, 5)]
    for key in expected:
        test(key in acc, "B-cross-robin")
    test(list(acc) == expected, "B-cross-row-order")
    denom = arb(900) * arb(1 << 36) ** 2
    totals = [arb(0), arb(0), arb(0)]
    for (z, kind), vals in acc.items():
        area = arb(200 if kind == 4 else 100) / (n * n)
        for j in range(3):
            totals[j] += area * arb(vals[j]) / denom
    return totals[0], totals[1], totals[2]


def enclose(raw, g, k, n, src):
    try:
        lines = raw.decode("ascii").splitlines()
    except UnicodeDecodeError:
        raise ValueError("B-header")
    test(len(lines) >= 3, "B-header")
    header, counts, *entries, end = lines
    parts = header.split()
    test(
        len(parts) == 7
        and parts[:2] == ["residual", "B"]
        and parts[2:5] == [str(k), str(g), str(n)]
        and parts[5].isdigit()
        and parts[6] == src
        and end == "end",
        "B-header",
    )
    c = int(parts[5])
    test(10**10 < c < 11 * 10**9, "B-header")
    test(counts == COUNTS.get(n), "B-counts")
    acc = {}
    for entry in entries:
        row_parts = entry.split()
        test(len(row_parts) == 10 and row_parts[0] == "row", "b-row-schema")
        try:
            z, kind, weight = int(row_parts[1]), int(row_parts[2]), int(row_parts[3])
            vals = [int(x) for x in row_parts[4:]]
        except ValueError:
            raise ValueError("b-row-schema")
        test(weight >= 0 and (kind == 0) == (weight == 0), "b-weight")
        key = (z, kind, weight)
        test(key not in acc, "b-duplicate")
        if kind in USED_SLOTS:
            test(all(v == 0 for v in vals[USED_SLOTS[kind] :]), "b-unused-slot")
        acc[key] = [arb(v) for v in vals]

    expected = expected_keys()
    for key in expected:
        test(key in acc, "b-robin" if key[1] in (4, 5) else "b-zone-row")
    expected_set = set(expected)
    test(all(key in expected_set for key in acc), "b-unknown-key")
    test(list(acc) == expected, "b-row-order")

    volume = arb(2000) / n**3
    w0 = 216 * 2**36
    r0 = arb(2**48) / (20 * w0 * 10**14)
    r1 = arb(2**66) / (w0 * 10**14 * 216000 * n)

    def term(z, t, j, power=2, axial=False):
        result = arb(0)
        for (zone, kind, w), row in acc.items():
            if (zone, kind) != (z, t):
                continue
            if kind == 0:
                test(w == 0, "b-weight")
                result += row[j]
            else:
                if t == 8:
                    if (w % 2 == 0) != axial:
                        continue
                    if axial:
                        w //= 2
                test(w > 0, "b-weight")
                result += row[j] / w
        return result * volume / (w0**power)

    def diffusion(z, j):
        return arb((15 if z <= 3 else 20) if j < 2 else (4 if z < 4 else 3)) / 10

    def loss(z, j):
        return (
            arb((30 if z < 4 else 40) if j < 2 else [80, 85, 130, 10, 55][z - 1]) / 1000
        )

    values = [arb(0) for _ in range(6)]
    robin_sq = [arb(0) for _ in range(4)]
    mass = [arb(0), arb(0)]
    div = [arb(0)] * 4
    grad = [arb(0)] * 4
    for z in range(1, 6):
        for j in (0, 1):
            mass[j] += term(z, 0, j, 1)
        for j in range(4):
            h = arb(10) / n
            thermal = 2 if j == 3 else 0
            values[j] += term(z, 1, j) * loss(z, thermal)
            rob = (term(z, 4, j) + term(z, 5, j) / 2) / h
            robin_sq[j] += rob
            values[j] += rob * g / 10000
            deriv = (
                4 * term(z, 2, j)
                + term(z, 3, j)
                + 12 * term(z, 8, j)
                + 3 * term(z, 8, j, axial=True)
            )
            values[j] += diffusion(z, thermal) * deriv / h**2
            div[j] += term(z, 6, j, 0) * r0**2 / loss(z, j)
            grad[j] += term(z, 7, j, 0) * r1**2 / diffusion(z, j)
        values[4] += term(z, 1, 4) * (20 if z <= 3 else 40) / 1000
        if z <= 3:
            values[5] += term(z, 1, 5) * 135 / 1000
    a, p, M, B, X, Y = values
    test(M > 0 and mass[0] > 0 and mass[1] > 0, "B-positive")
    H = B - X - Y + M * c / D
    error = ((grad[2] + div[2]) * (grad[3] + div[3])).sqrt()
    delta = [x.sqrt() for x in div]
    gap = arb(c) / D - arb(k) / 1000
    ticks = []
    args = []
    for s, t in ((-1, 10), (1, 9)):

        def norm(i):
            return (
                sum(term(z, t, i, 0) / diffusion(z, 2 * i) for z in range(1, 6)).sqrt()
                * r1
            )

        fuel = (norm(1) * 16 / 27 + delta[2] + delta[3] * 4 / 27) * 69 / 25
        outside = grad[3].sqrt() + 2 * delta[3]
        N = (
            norm(0) ** 2 + (delta[0] + delta[1] + (fuel**2 + outside**2).sqrt()) ** 2
        ).sqrt()
        L = (a + p + 2 * s * M - (mass[0] + s * mass[1]) ** 2 / 200600000).sqrt()
        b, u, l = floor(s * H - error), -floor(-N), -floor(-L)
        args.extend([b, u, l])
        m = arb(floor(M)) / S
        offset = arb(b) / S
        U, V = arb(u) / S, arb(l) / S
        A = 4 * s * m - V**2
        B1 = 4 * (gap * m + s * offset) - 2 * U * V
        C = 4 * gap * offset - U**2
        disc = B1**2 - 4 * A * C
        test(B1 > 0 and s * A > 0 and C < 0 and disc > 0, "B-ray")
        root = -2 * C / (B1 + disc.sqrt())
        tick_fmpz = (root * D).ceil().unique_fmpz()
        test(tick_fmpz is not None, "ambiguous")
        tick = int(tick_fmpz)
        f = lambda d: (A * d + B1) * d + C
        test(
            0 < tick
            and arb(tick) / D < gap
            and f(arb(tick) / D) > 0
            and f(arb(tick - 1) / D) < 0,
            "B-sign",
        )
        ticks.append(c + s * tick)
    R_res = (grad[0] + (delta[0] + (grad[2].sqrt() / 2 + delta[2]) * 69 / 25) ** 2).sqrt()
    P_res = (grad[1] + (delta[1] + (grad[3].sqrt() / 2 + delta[3]) * 2) ** 2).sqrt()
    Lx = (a - mass[0] ** 2 / 200600000).sqrt()
    Lp = (p - mass[1] ** 2 / 200600000).sqrt()
    summary = {
        "c": arb(c) / D,
        "Ax": a,
        "Ap": p,
        "R": R_res,
        "P": P_res,
        "Lx": Lx,
        "Lp": Lp,
        "robin_x2": robin_sq[0],
        "robin_p2": robin_sq[1],
    }
    return [g, n, k, c, *ticks, floor(M), *args], summary


def enclose_shift(k, g, gp, row4, sum4, row5, sum5, cross_vals):
    uv_b, u2_b, v2_b = cross_vals
    tol = arb(10) ** (-50)
    test(
        u2_b.overlaps(sum5["robin_x2"])
        and v2_b.overlaps(sum4["robin_p2"])
        and abs(u2_b - sum5["robin_x2"]) < tol
        and abs(v2_b - sum4["robin_p2"]) < tol,
        "B-cross-self",
    )
    k0_b = arb(k) / 1000
    g_b, gp_b = arb(g) / 10000, arb(gp) / 10000
    k_lo_i, k_hi_i = row4[4], row4[5]
    kp_lo_i, kp_hi_i = row5[4], row5[5]
    k_lo, k_hi = arb(k_lo_i) / D, arb(k_hi_i) / D
    kp_lo, kp_hi = arb(kp_lo_i) / D, arb(kp_hi_i) / D
    test(k_lo > k0_b and kp_lo > k0_b and gp > g, "B-shift-order")
    dk = max(row4[3] - k_lo_i, k_hi_i - row4[3])
    dkp = max(row5[3] - kp_lo_i, kp_hi_i - row5[3])
    P_tot = ceil(sum4["P"] + (arb(dk) / D) * sum4["Lp"])
    R_tot = ceil(sum5["R"] + (arb(dkp) / D) * sum5["Lx"])
    Ap_sqrt = ceil(sum4["Ap"].sqrt())
    Ax_sqrt = ceil(sum5["Ax"].sqrt())
    ep_A = ceil((arb(P_tot) / S) / (k_lo - k0_b))
    ex_A = ceil((arb(R_tot) / S) / (kp_lo - k0_b))
    rp = ceil((arb(P_tot) / S) / (4 * (k_lo - k0_b) * k0_b * g_b).sqrt())
    rx = ceil((arb(R_tot) / S) / (4 * (kp_lo - k0_b) * k0_b * gp_b).sqrt())
    u2 = ceil(u2_b)
    v2 = ceil(v2_b)
    uv = floor(uv_b)
    w_num = 9 * v2 * S * S - 24 * rp * uv * S + 16 * rp * rp * u2
    test(w_num > 0, "B-shift-radicand")
    w = ceil((arb(w_num) / (arb(S) ** 3)).sqrt())
    fast_num = (
        24 * uv * S * S
        - rp * (16 * u2 * S + 16 * rx * rx + 9 * S * S)
        - 8 * rx * w * S
    )
    test(fast_num > 0, "B-shift-positive")
    fast_lb = fast_num // (24 * S * S)
    denom_ub = ((Ax_sqrt + ex_A) * (Ap_sqrt + ep_A) + S - 1) // S
    test(fast_lb > 0 and denom_ub > 0, "B-shift-positive")
    shift_num = (gp - g) * kp_lo_i * fast_lb
    shift_den = denom_ub * 100
    shift_tick = (shift_num - 1) // shift_den
    test(P_tot * 10**10 <= ep_A * (k_lo_i - k * 10**7), "B-shift-energy")
    test(R_tot * 10**10 <= ex_A * (kp_lo_i - k * 10**7), "B-shift-energy")
    test(P_tot * P_tot * 10**17 <= 4 * (k_lo_i - k * 10**7) * k * g * rp * rp, "B-shift-trace")
    test(R_tot * R_tot * 10**17 <= 4 * (kp_lo_i - k * 10**7) * k * gp * rx * rx, "B-shift-trace")
    test(w_num <= w * w * S, "B-shift-radicand")
    test(24 * fast_lb * S * S <= fast_num, "B-shift-positive")
    test((Ax_sqrt + ex_A) * (Ap_sqrt + ep_A) <= denom_ub * S, "B-shift-denom")
    test(shift_tick * shift_den < shift_num <= (shift_tick + 1) * shift_den, "B-shift-tick")
    test(shift_tick > 1500000, "B-shift-threshold")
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


def verify(root):
    src_bytes = Path("SOURCE.md").read_bytes()
    check_source(src_bytes)
    src = hashlib.sha256(src_bytes).hexdigest()
    fine_rows = {}
    fine_sums = {}
    for law in [4692, 5000]:
        name = f"B{law}."
        idx_raw = read(root, name + "idx")
        mat_raw = read(root, name + "mat")
        k, g = check_index(idx_raw, mat_raw, law, src)
        width = []
        for n in (8, 16):
            vals, summary = enclose(read(root, name + str(n)), g, k, n, src)
            print(*vals)
            width.append(vals[5] - vals[4])
            if n == 16:
                fine_rows[law] = vals
                fine_sums[law] = summary
        test(width[0] >= 12 * width[1] > 0, "B-refinement")
    cross_vals = check_cross(
        read(root, "Bcross.16"), 1021, 4692, 5000, 16, src
    )
    shift_row = enclose_shift(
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
    verify(Path(sys.argv[1]))
