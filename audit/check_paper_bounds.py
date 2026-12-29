"""Reconcile both tables, abstract theorem targets, numerical rows and scope."""

import hashlib
import re
from fractions import Fraction as Q
from math import isqrt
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
    need(
        re.findall(r"^theorem (\w+)", source, re.MULTILINE) == THEOREMS, "theorem list"
    )
    need(
        hashlib.sha256(source.encode()).hexdigest()
        == "2fec1cae547c7c2d9e541a6602a0b0e67c6d3e8887bf15c9347bb6b05e5ab766",
        "theorem source",
    )


def reconcile(tex, source, rows):
    lean(source)
    need(len(rows) == 4, "coverage")
    lines = []
    for row, (law, n) in zip(rows, [(4692, 8), (4692, 16), (5000, 8), (5000, 16)]):
        g, N, k, c, lo, hi, M, bm, um, lm, bp, up, lp = map(int, row.split())
        need((g, N) == (law, n) and k == 1021, "law-grid")
        need(k * 10**7 < lo < c < hi, "tick-order")
        need(M > 0 and min(um, lm, up, lp) > 0, "sign-data")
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
        "The enclosures overlap",
        "0.4692",
        "1.60265 pcm",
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
        == "00621798ba7e82a3ba511dbe332c262918baa7ab407d0c52fc93504a9faaa294",
        "paper-source",
    )


if __name__ == "__main__":
    reconcile(
        Path("paper/main.tex").read_text(),
        Path("lean/Enclosure.lean").read_text(),
        Path("bounds.tsv").read_text().splitlines(),
    )
    print("PASS all paper rows, Lean inputs, strict margins, scope and identity")
