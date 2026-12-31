"""Reconcile enclosure tables, quantitative shift theorem, Lean targets, numerical rows and scope."""

import hashlib
import re
from pathlib import Path

THEOREMS = [
    "polarization",
    "completion",
    "border",
    "indexUpper",
    "coercivity",
    "fiveMaterials",
    "projected",
    "boxSum",
    "squareBound",
    "reservedTraceBound",
    "twoBallInnerProduct",
    "shiftLowerBound",
    "signedCorrection",
    "orientedSign",
    "restrictedSchur",
    "expansion",
    "exclusion",
    "spectral",
    "endpoints4692n8",
    "endpoints4692n16",
    "endpoints5000n8",
    "endpoints5000n16",
    "shiftCert",
    "shiftJoined",
    "refinement",
    "externalBridge",
]


def need(condition, reason):
    if not condition:
        raise ValueError(reason)


def lean(source):
    need(
        not re.search(
            r"\b(sorry\w*|admit|axiom|native_decide|unsafe|extern|partial|Classical|implemented_by)\b",
            source,
        ),
        "forbidden Lean token",
    )
    need(re.findall(r"^import (.*)$", source, re.MULTILINE) == ["Init"], "Lean imports")
    need("set_option autoImplicit false" in source, "autoImplicit")
    need(
        re.findall(r"^theorem (\w+)", source, re.MULTILINE) == THEOREMS, "theorem list"
    )
    need(
        hashlib.sha256(source.encode()).hexdigest()
        == "7e1df9901cb4e260ec9853972da0a4fd6908eb4a11833d35b2467154b6b00aed",
        "theorem source",
    )


def reconcile(tex, source, rows):
    lean(source)
    need(len(rows) == 5, "coverage")
    lines = []
    fine_lo = {}
    for row, (law, n) in zip(rows[:4], [(4692, 8), (4692, 16), (5000, 8), (5000, 16)]):
        g, N, k, c, lo, hi, M, bm, um, lm, bp, up, lp = map(int, row.split())
        need((g, N) == (law, n) and k == 1021, "law-grid")
        need(k * 10**7 < lo < c < hi, "tick-order")
        need(M > 0 and min(um, lm, up, lp) > 0, "sign-data")
        if n == 16:
            fine_lo[g] = lo
        scale = 10**16
        gap = (c - k * 10**7) * 10**6
        for sign, d, b, u, l in [(-1, c - lo, bm, um, lm), (1, hi - c, bp, up, lp)]:
            x = d * 10**6
            need(
                0 < x < gap
                and (u * scale + x * l) ** 2
                < 4 * scale * (gap + sign * x) * (x * M + b * scale),
                "endpoint-margin",
            )
            if sign > 0:
                need(
                    4 * M * scale > l * l and 4 * (gap * M + b * scale) > 2 * u * l,
                    "upper-ray",
                )
        literals = ["(" + v + ")" if v.startswith("-") else v for v in row.split()[2:]]
        need(
            f"theorem endpoints{g}n{n} :\n    test " + " ".join(literals) + " = true"
            in source,
            "lean-binding",
        )

        def fixed(i, d):
            return f"{i // 10**d}.{i % 10**d:0{d}d}"

        lines.append(
            "\\result"
            + "".join(
                "{" + field + "}"
                for field in (
                    "0.4692" if g == 4692 else "1/2",
                    str(n),
                    fixed(lo, 10),
                    fixed(hi, 10),
                    fixed(hi - lo, 5),
                )
            )
        )

    # Reconcile 5th row: quantitative Robin shift certificate
    sp = rows[4].split()
    need(len(sp) == 21 and sp[0] == "shift", "shift-schema")
    (
        k,
        g,
        gp,
        k_lo,
        kp_lo,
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
    ) = map(int, sp[1:])
    need(
        (k, g, gp) == (1021, 4692, 5000)
        and k_lo == fine_lo[4692]
        and kp_lo == fine_lo[5000],
        "shift-binding",
    )
    S = 10**16
    gap = k_lo - k * 10**7
    gapp = kp_lo - k * 10**7
    need(
        min(
            gap,
            gapp,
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
        )
        > 0,
        "shift-positive",
    )
    need(P_tot * 10**10 <= ep_A * gap and R_tot * 10**10 <= ex_A * gapp, "shift-energy")
    need(
        P_tot * P_tot * 10**17 <= 4 * gap * k * g * rp * rp
        and R_tot * R_tot * 10**17 <= 4 * gapp * k * gp * rx * rx,
        "shift-trace",
    )
    w_rad = 9 * v2 * S * S - 24 * rp * uv * S + 16 * rp * rp * u2
    need(0 < w_rad <= w * w * S, "shift-radicand")
    fast_rhs = (
        24 * uv * S * S
        - rp * (16 * u2 * S + 16 * rx * rx + 9 * S * S)
        - 8 * rx * w * S
    )
    need(24 * fast_lb * S * S <= fast_rhs, "shift-positive")
    need((Ax_sqrt + ex_A) * (Ap_sqrt + ep_A) <= denom_ub * S, "shift-denom")
    need(shift_tick * denom_ub * 100 < (gp - g) * kp_lo * fast_lb, "shift-margin")
    need(shift_tick > 1500000, "shift-threshold")
    need(
        "theorem shiftCert :\n    shiftTest " + " ".join(sp[1:]) + " = true" in source,
        "lean-shift-binding",
    )
    shift_pcm = f"{shift_tick // 10**7}.{shift_tick % 10**7:07d}"
    shift_abs = f"{shift_tick // 10**6}.{shift_tick % 10**6:06d}"
    need(
        shift_pcm in tex
        and f"{shift_abs}\\times 10^{{-6}}" in tex
        and "0.15\\text{ pcm}" in tex,
        "paper-shift",
    )

    need(re.findall(r"^\\result.*$", tex, re.M) == lines, "paper-bounds")
    need(tex.count(r"\paragraph{Author and AI-Use Disclosure.}") == 1, "disclosure")
    for s in ["Anders Houlberg", "0009-0001-5943-3957", "anders@ainders.dk"]:
        need(s in tex, "identity")
    for s in [
        "1.02903",
        "1.02899",
        "1.02911",
        "1.02934",
        "1.02912",
        "1.02918",
        "1.02896692",
        "1.0290036",
        "VENTURE",
        "Mendes",
        "FeenoX",
        "COMSOL",
        "Frontiers",
        "References",
    ]:
        need(s in tex, "comparison")
    for s in [
        "overlap by",
        "0.4692",
        "1.60265",
        "0.1517073",
        "k_0=1.021",
        "89,013",
        "Two external programs",
        "No priority claim",
    ]:
        need(s in tex, "scope")
    for name in ["A4692", "A5000", "B4692", "B5000"]:
        pivot = Path("records/" + name + ".idx").read_text().split()[-2]
        need(tex.count(pivot) == 1, "paper-pivot")
    need(
        hashlib.sha256(tex.encode()).hexdigest()
        == "a80a8fc4f2bcb5c5c81ad85f59b3fb9bf97a341f349ae819fd270df4f2208ffa",
        "paper-source",
    )


if __name__ == "__main__":
    reconcile(
        Path("paper/main.tex").read_text(),
        Path("lean/Enclosure.lean").read_text(),
        Path("bounds.tsv").read_text().splitlines(),
    )
    print("PASS all paper rows, shift theorem, Lean inputs, strict margins, scope and identity")
