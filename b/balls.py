"""Outward Arb computation including the residual sums and root isolation."""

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
        len(idx) == 24
        and idx[:2] == ["index", "B"]
        and idx[2:4] == ["1021", str(law)]
        and idx[4:7] == ["3", "4", src],
        "B-binding",
    )
    test(
        idx[7:18]
        == "34272 67968 6084 56052 468 484611 7752 4338 7752 36 81".split(),
        "B-geometry",
    )
    test(
        idx[18:22] == ["83904", "770205", "89012", "89013"]
        and idx[23:] == ["8242"],
        "B-index",
    )
    try:
        border = int(idx[22])
    except ValueError:
        raise ValueError("B-border")
    test(border > 0, "B-border")
    test(b"\n" in mat_raw, "B-form")
    header, body = mat_raw.split(b"\n", 1)
    test(
        len(body) == 35 * 529 * 8
        and header
        == f"matrix B 1021 {law} 3 4 {src} 34272 67968 6084 56052 468 484611 7752 4338 7752 36 81".encode(),
        "B-form",
    )
    return 1021, law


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
            values[j] += (term(z, 4, j) + term(z, 5, j) / 2) * g / (10000 * h)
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
        # Solve the quadratic using balls and check adjacent lattice sites.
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
    return [g, n, k, c, *ticks, floor(M), *args]


def verify(root):
    src_bytes = Path("SOURCE.md").read_bytes()
    check_source(src_bytes)
    src = hashlib.sha256(src_bytes).hexdigest()
    for law in [4692, 5000]:
        name = f"B{law}."
        idx_raw = read(root, name + "idx")
        mat_raw = read(root, name + "mat")
        k, g = check_index(idx_raw, mat_raw, law, src)
        width = []
        for n in (8, 16):
            vals = enclose(read(root, name + str(n)), g, k, n, src)
            print(*vals)
            width.append(vals[5] - vals[4])
        test(width[0] >= 12 * width[1] > 0, "B-refinement")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
