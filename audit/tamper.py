"""Mutate private copies. A control passes only on its designated tag."""

from pathlib import Path
import hashlib, shutil, subprocess, sys, tempfile
from check_paper_bounds import reconcile, lean, need

sys.path.insert(0, str(Path.cwd()))
from a.endpoint import accepted, rows, check_source
from b.balls import (
    check_index as b_check_index,
    check_source as b_check_source,
    enclose as b_enclose,
    read as b_read,
)

scratch = Path(sys.argv[1])
a_pins = {name: d for d, name in map(str.split, Path("a/pins").read_text().splitlines())}
src_hash = hashlib.sha256(Path("SOURCE.md").read_bytes()).hexdigest()

EXPECTED_COUNTS = {
    "fault_harness": 5,
    "source_a": 5,
    "source_b": 5,
    "a_index_matrix": 32,
    "exe_relabel": 4,
    "a_residual": 124,
    "b_pins": 8,
    "b_index_matrix": 34,
    "b_residual": 156,
    "end_to_end_solver": 5,
    "b_face_invariants": 4,
    "lean_guard": 11,
    "paper_bounds": 14,
}
EXPECTED_TOTAL = 407

observed = {family: set() for family in EXPECTED_COUNTS}
total = 0


def record_case(family, case_id):
    global total
    if family not in observed:
        raise RuntimeError(f"unknown family {family}")
    if case_id in observed[family]:
        raise RuntimeError(f"duplicate case {family}:{case_id}")
    observed[family].add(case_id)
    total += 1


def rejects(family, case_id, tag, fn, *args):
    try:
        fn(*args)
    except ValueError as e:
        need(str(e) == tag, f"{family}:{case_id}: expected {tag}, got {e}")
        record_case(family, case_id)
        return
    raise RuntimeError(f"accepted {family}:{case_id} ({tag})")


def reject_exe(family, case_id, tag, *args):
    proc = subprocess.run(args, capture_output=True, text=True)
    need(
        proc.returncode > 0 and proc.stderr.strip() == tag,
        f"{family}:{case_id}: expected {tag}, got rc={proc.returncode} stderr={proc.stderr!r}",
    )
    record_case(family, case_id)


def reject_py(family, case_id, last_line, *args):
    proc = subprocess.run(args, capture_output=True, text=True)
    lines = proc.stderr.strip().splitlines()
    tail = lines[-1] if lines else ""
    need(
        proc.returncode > 0 and tail == last_line,
        f"{family}:{case_id}: expected {last_line!r}, got rc={proc.returncode} tail={tail!r}",
    )
    record_case(family, case_id)


def change(row, i, value):
    a = row.split()
    need(a[i] != str(value), "unchanged")
    a[i] = str(value)
    return " ".join(a)


def payload(lines):
    return ("\n".join(lines) + "\n").encode()


def record(name):
    return Path("records", name).read_bytes()


# 1. Fault harness (A production invariants on unrepresentable corrupt in-memory data)
for test, tag in [
    ("axis", "axis-flux"),
    ("node", "asymmetric-field"),
    ("trace", "face-trace"),
    ("flux", "interior-flux"),
    ("overflow", "square"),
]:
    reject_exe("fault_harness", test, tag, scratch / "fault", test)

# 2. SOURCE.md hash checks (both A and B)
original = Path("SOURCE.md").read_bytes()
for idx, (old, new) in enumerate(
    [
        (b"0.135", b"0.134"),
        (b"280.", b"279."),
        (b"322232214", b"322222214"),
        (b"0.055", b"0.050"),
        (b"360", b"361"),
    ]
):
    mut = original.replace(old, new)
    rejects("source_a", f"mut-{idx}", "source", check_source, mut)
    rejects("source_b", f"mut-{idx}", "B-source", b_check_source, mut)

# 3. A & B index/matrix semantic controls, relabeling controls, and A & B residual semantic controls
for g in [4692, 5000]:
    other = 9692 - g

    # A index & matrix
    mat = record(f"A{g}.mat")
    idx = record(f"A{g}.idx")
    accepted(idx, mat, g, a_pins)
    for i, value, tag in [
        (0, "wrong", "index-schema"),
        (2, "1022", "k0"),
        (3, other, "gamma"),
        (4, 4, "index-mesh"),
        (6, "0", "index-source"),
        (7, 0, "index-counts"),
        (20, 89013, "inertia"),
        (21, 89014, "inertia"),
        (22, -1, "pivot-or-front"),
        (22, 1, "pivot-digest"),
        (23, 8217, "pivot-or-front"),
    ]:
        rejects(
            "a_index_matrix",
            f"idx-{g}-{i}-{value}",
            tag,
            accepted,
            payload([change(idx.decode(), i, value)]),
            mat,
            g,
            a_pins,
        )
    for cid, data, tag in [
        ("size-short", mat[:-1], "matrix-size"),
        ("size-long", mat + b"0", "matrix-size"),
        ("header-k0", mat.replace(b"1021", b"1022", 1), "matrix-header"),
        ("body-bit", mat[:-1] + bytes([mat[-1] ^ 1]), "matrix-digest"),
        ("other-law", record(f"A{other}.mat"), "matrix-header"),
    ]:
        rejects("a_index_matrix", f"mat-{g}-{cid}", tag, accepted, idx, data, g, a_pins)

    # B index & matrix (post-pin semantic controls)
    b_mat = record(f"B{g}.mat")
    b_idx = record(f"B{g}.idx")
    if b_check_index(b_idx, b_mat, g, src_hash) != (1021, g):
        raise RuntimeError(f"valid B index check failed for {g}")
    for i, value, tag in [
        (0, "wrong", "B-binding"),
        (2, "1022", "B-binding"),
        (3, other, "B-binding"),
        (4, 4, "B-binding"),
        (6, "0", "B-binding"),
        (7, 0, "B-geometry"),
        (12, 0, "B-geometry"),
        (16, 0, "B-geometry"),
        (20, 89013, "B-index"),
        (21, 89014, "B-index"),
        (22, 0, "B-border"),
        (23, 8243, "B-index"),
    ]:
        rejects(
            "b_index_matrix",
            f"idx-{g}-{i}-{value}",
            tag,
            b_check_index,
            payload([change(b_idx.decode(), i, value)]),
            b_mat,
            g,
            src_hash,
        )
    for cid, data, tag in [
        ("size-short", b_mat[:-1], "B-form"),
        ("size-long", b_mat + b"0", "B-form"),
        ("header-k0", b_mat.replace(b"1021", b"1022", 1), "B-form"),
        ("header-src", b_mat.replace(src_hash.encode(), b"0" * 64, 1), "B-form"),
        ("other-law", record(f"B{other}.mat"), "B-form"),
    ]:
        rejects(
            "b_index_matrix",
            f"mat-{g}-{cid}",
            tag,
            b_check_index,
            b_idx,
            data,
            g,
            src_hash,
        )

    # Compiled executable matrix-content relabeling controls
    for family in ["A", "B"]:
        path = scratch / "relabel"
        path.write_bytes(
            record(f"{family}{other}.mat").replace(
                str(other).encode(), str(g).encode(), 1
            )
        )
        reject_exe(
            "exe_relabel",
            f"{family}-{g}",
            "matrix-content",
            scratch / (family + ".idx"),
            str(g),
            path,
        )

    for n in [8, 16]:
        # A residual
        raw = record(f"A{g}.{n}")
        lines = raw.decode().splitlines()
        rows(raw, 1021, g, n, a_pins)

        def negative_a(cid, new, tag):
            rejects("a_residual", f"A{g}.{n}:{cid}", tag, rows, payload(new), 1021, g, n, a_pins)

        for zone in range(1, 6):
            negative_a(f"zone-{zone}", [s for s in lines if not s.startswith(f"row {zone} ")], "zone-row")
        for q, t in [(4, 4), (4, 5), (5, 5)]:
            negative_a(f"robin-{q}-{t}", [s for s in lines if not s.startswith(f"row {q} {t} ")], "robin")
        for i in range(1, 12):
            negative_a(f"counts-{i}", [lines[0], change(lines[1], i, 0), *lines[2:]], "counts")
        for i, value, tag in [
            (1, "B", "residual-schema"),
            (2, 1022, "residual-binding"),
            (3, other, "residual-binding"),
            (4, 9, "residual-binding"),
            (5, 1, "centre"),
            (6, "0", "residual-source"),
        ]:
            negative_a(f"header-{i}", [change(lines[0], i, value), *lines[1:]], tag)
        negative_a("footer", lines[:-1], "footer")
        negative_a("duplicate", lines[:3] + lines[2:], "duplicate")
        negative_a("row-schema", lines[:2] + [lines[2] + " 0"] + lines[3:], "row-schema")
        negative_a("row-order", lines[:2] + [lines[3], lines[2]] + lines[4:], "row-order")
        negative_a("row-val", lines[:2] + [change(lines[2], 4, "0")] + lines[3:], "residual-digest")
        negative_a("extra-unknown", lines[:-1] + ["row 6 1 1 0 0 0 0 0 0", "end"], "row-order")

        # B residual (post-pin semantic controls)
        b_raw = record(f"B{g}.{n}")
        b_lines = b_raw.decode().splitlines()
        b_valid = b_enclose(b_raw, g, 1021, n, src_hash)
        if b_valid[0] != g or b_valid[1] != n:
            raise RuntimeError(f"valid B enclose failed for {g}.{n}")

        def negative_b_bytes(cid, blob, tag, k=1021, law=g, mesh=n, s_hash=src_hash):
            rejects("b_residual", f"B{g}.{n}:{cid}", tag, b_enclose, blob, law, k, mesh, s_hash)

        def negative_b_lines(cid, new_lines, tag, k=1021, law=g, mesh=n, s_hash=src_hash):
            negative_b_bytes(cid, payload(new_lines), tag, k=k, law=law, mesh=mesh, s_hash=s_hash)

        negative_b_bytes(
            "equal-len-sub-2-9-1",
            b_raw.replace(b"row 2 9 1 ", b"row 6 9 1 ", 1),
            "b-zone-row",
        )
        negative_b_bytes(
            "axial-robin-loss-5-5-25",
            b_raw.replace(b"row 5 5 25 ", b"row 6 5 25 ", 1),
            "b-robin",
        )
        negative_b_bytes(
            "lateral-robin-loss-4-4-1",
            b_raw.replace(b"row 4 4 1 ", b"row 6 4 1 ", 1),
            "b-robin",
        )
        for zone in range(1, 6):
            negative_b_lines(
                f"zone-{zone}",
                [s for s in b_lines if not s.startswith(f"row {zone} ")],
                "b-zone-row",
            )
        for q, t in [(4, 4), (4, 5), (5, 5)]:
            negative_b_lines(
                f"robin-{q}-{t}",
                [s for s in b_lines if not s.startswith(f"row {q} {t} ")],
                "b-robin",
            )
        negative_b_lines("row-order", b_lines[:2] + [b_lines[3], b_lines[2]] + b_lines[4:], "b-row-order")
        negative_b_lines("duplicate", b_lines[:3] + b_lines[2:], "b-duplicate")
        negative_b_bytes("weight-zero-t1", b_raw.replace(b"row 1 1 1 ", b"row 1 1 0 ", 1), "b-weight")
        negative_b_bytes("weight-neg-t1", b_raw.replace(b"row 1 1 1 ", b"row 1 1 -1 ", 1), "b-weight")
        negative_b_bytes("weight-pos-t0", b_raw.replace(b"row 1 0 0 ", b"row 1 0 1 ", 1), "b-weight")
        negative_b_bytes(
            "unused-slot-t0",
            b_raw.replace(b" 0 0 0 0\nrow 1 1 1 ", b" 1 0 0 0\nrow 1 1 1 ", 1),
            "b-unused-slot",
        )
        negative_b_lines(
            "unused-slot-t6",
            [change(s, 8, 1) if s.startswith("row 1 6 1 ") else s for s in b_lines],
            "b-unused-slot",
        )
        negative_b_lines(
            "unused-slot-t9",
            [change(s, 6, 1) if s.startswith("row 1 9 1 ") else s for s in b_lines],
            "b-unused-slot",
        )
        negative_b_lines("unknown-key", b_lines[:-1] + ["row 6 1 1 0 0 0 0 0 0", "end"], "b-unknown-key")
        negative_b_lines("row-schema", b_lines[:2] + [b_lines[2] + " 0"] + b_lines[3:], "b-row-schema")
        negative_b_lines("wrong-k0", [change(b_lines[0], 2, 1022), *b_lines[1:]], "B-header")
        negative_b_lines("wrong-gamma", [change(b_lines[0], 3, other), *b_lines[1:]], "B-header")
        negative_b_lines("wrong-mesh-hdr", [change(b_lines[0], 4, 9), *b_lines[1:]], "B-header")
        negative_b_lines("wrong-mesh-arg", [change(b_lines[0], 4, 9), *b_lines[1:]], "B-counts", mesh=9)
        negative_b_lines("wrong-src", [change(b_lines[0], 6, "0" * 64), *b_lines[1:]], "B-header")
        negative_b_lines("wrong-centre", [change(b_lines[0], 5, 1), *b_lines[1:]], "B-header")
        negative_b_lines("footer", b_lines[:-1], "B-header")
        for i in range(1, 12):
            negative_b_lines(f"counts-{i}", [b_lines[0], change(b_lines[1], i, 0), *b_lines[2:]], "B-counts")

# 4. Separate B hash-pin truncation tests
with tempfile.TemporaryDirectory(dir=scratch) as root:
    for name in sorted(Path("records").glob("B*")):
        blob = name.read_bytes()
        (Path(root) / name.name).write_bytes(blob[:-1])
        rejects("b_pins", name.name, "B-" + name.name, b_read, Path(root), name.name)

# 5. End-to-end solver & geometry tamper controls (checked through actual verifier code)
b_mat_tamper = scratch / "tamper_b_matrix.py"
if not b_mat_tamper.exists():
    b_mat_src = Path("b/matrix.py").read_text()
    if "[80, 85, 130]" not in b_mat_src:
        raise RuntimeError("expected zone table missing in b/matrix.py")
    b_mat_tamper.write_text(b_mat_src.replace("[80, 85, 130]", "[10, 85, 130]", 1))
reject_py(
    "end_to_end_solver",
    "b-matrix-xsec",
    "ValueError: reaction",
    sys.executable,
    str(b_mat_tamper),
    "4692",
    str(scratch / "tamper_b.mat"),
)

a_mat_tamper = scratch / "tamper_a_matrix.py"
if not a_mat_tamper.exists():
    a_mat_src = Path("a/matrix.py").read_text()
    if '".08"' not in a_mat_src:
        raise RuntimeError("expected zone table missing in a/matrix.py")
    a_mat_tamper.write_text(a_mat_src.replace('".08"', '".01"', 1))
reject_py(
    "end_to_end_solver",
    "a-matrix-xsec",
    "ValueError: local-form",
    sys.executable,
    str(a_mat_tamper),
    "4692",
    str(scratch / "tamper_a.mat"),
)

cpp_flags = [
    "clang++",
    "-std=c++20",
    "-pthread",
    "-DNDEBUG",
    "-ffp-contract=off",
    "-O3",
    "-ftrapv",
]

tip_dir = scratch / "e2e_tip"
tip_exe = tip_dir / "res"
if not tip_exe.exists():
    tip_dir.mkdir(exist_ok=True)
    geom_src = Path("b/geometry.h").read_text()
    if "z >= 14;" not in geom_src:
        raise RuntimeError("expected rod-tip guard missing in b/geometry.h")
    (tip_dir / "geometry.h").write_text(geom_src.replace("z >= 14;", "z >= 13;", 1))
    shutil.copy2("b/residual.cpp", tip_dir / "residual.cpp")
    subprocess.run([*cpp_flags, str(tip_dir / "residual.cpp"), "-o", str(tip_exe)], check=True)
tip_proc = subprocess.run([str(tip_exe), "8", "4692"], capture_output=True, check=True)
tip_counts = tip_proc.stdout.decode().splitlines()[1].split()
if tip_counts[10] == "256":
    raise RuntimeError("mutated rod tip did not alter partial tip census")
rejects(
    "end_to_end_solver",
    "b-geometry-tip",
    "B-counts",
    b_enclose,
    tip_proc.stdout,
    4692,
    1021,
    8,
    src_hash,
)

xsec_dir = scratch / "e2e_xsec"
xsec_exe = xsec_dir / "res"
if not xsec_exe.exists():
    xsec_dir.mkdir(exist_ok=True)
    shutil.copy2("b/geometry.h", xsec_dir / "geometry.h")
    res_src = Path("b/residual.cpp").read_text()
    if "{80, 85, 130, 10, 55}" not in res_src:
        raise RuntimeError("expected cross-section table missing in b/residual.cpp")
    (xsec_dir / "residual.cpp").write_text(
        res_src.replace("{80, 85, 130, 10, 55}", "{80, 86, 130, 10, 55}", 1)
    )
    subprocess.run([*cpp_flags, str(xsec_dir / "residual.cpp"), "-o", str(xsec_exe)], check=True)
xsec_proc = subprocess.run([str(xsec_exe), "8", "4692"], capture_output=True, check=True)
if xsec_proc.stdout == record("B4692.8"):
    raise RuntimeError("mutated cross-section did not alter residual output")
rejects(
    "end_to_end_solver",
    "b-residual-xsec-enclose",
    "B-ray",
    b_enclose,
    xsec_proc.stdout,
    4692,
    1021,
    8,
    src_hash,
)
with tempfile.TemporaryDirectory(dir=scratch) as xroot:
    (Path(xroot) / "B4692.8").write_bytes(xsec_proc.stdout)
    rejects("end_to_end_solver", "b-residual-xsec", "B-B4692.8", b_read, Path(xroot), "B4692.8")

# 5b. Verifier B face-invariant controls (one unit on one side of one face)
face_ctrl_dir = scratch / "b_face_ctrl"
face_ctrl_exe = face_ctrl_dir / "res"
if not face_ctrl_exe.exists():
    face_ctrl_dir.mkdir(exist_ok=True)
    shutil.copy2("b/geometry.h", face_ctrl_dir / "geometry.h")
    shutil.copy2("b/residual.cpp", face_ctrl_dir / "residual.cpp")
    subprocess.run([*cpp_flags, str(face_ctrl_dir / "residual.cpp"), "-o", str(face_ctrl_exe)], check=True)
face_ctrl_proc = subprocess.run([str(face_ctrl_exe), "8", "4692"], capture_output=True, check=True)
if face_ctrl_proc.stdout != record("B4692.8"):
    raise RuntimeError("unmutated B residual copy did not stay byte-identical to records/B4692.8")

res_src_base = Path("b/residual.cpp").read_text()
trace_stmt = "trace[f] = edge(b, sgn);"
side_stmt = "Long(num < 0 ? -rounded : rounded);"
if trace_stmt not in res_src_base or res_src_base.count(side_stmt) != 1:
    raise RuntimeError("expected face-invariant target statements missing in b/residual.cpp")

for tag, old_stmt, new_stmt in [
    (
        "interface",
        trace_stmt,
        "trace[f] = edge(b, sgn) + (other && x == 1 && y == 0 && k == 0 && side == 0 && a == 0 && f == 0 ? 1 : 0);",
    ),
    (
        "x-normal",
        side_stmt,
        "Long(num < 0 ? -rounded : rounded) + (x == 1 && y == 0 && k == 0 && side == 0 && a == 0 && f == 0 ? 1 : 0);",
    ),
    (
        "y-normal",
        side_stmt,
        "Long(num < 0 ? -rounded : rounded) + (x == 1 && y == 1 && k == 0 && side == 2 && a == 0 && f == 0 ? 1 : 0);",
    ),
    (
        "z-normal",
        side_stmt,
        "Long(num < 0 ? -rounded : rounded) + (x == 0 && y == 0 && k == 1 && side == 4 && a == 0 && f == 0 ? 1 : 0);",
    ),
]:
    fdir = scratch / f"b_face_{tag}"
    fexe = fdir / "res"
    if not fexe.exists():
        fdir.mkdir(exist_ok=True)
        shutil.copy2("b/geometry.h", fdir / "geometry.h")
        (fdir / "residual.cpp").write_text(res_src_base.replace(old_stmt, new_stmt, 1))
        subprocess.run([*cpp_flags, str(fdir / "residual.cpp"), "-o", str(fexe)], check=True)
    reject_exe("b_face_invariants", tag, tag, fexe, "8", "4692")

# 6. Lean guard controls
src = Path("lean/Enclosure.lean").read_text()
for symbol in [
    "sorry",
    "axiom",
    "unsafe",
    "Classical.choice",
    "admit",
    "native_decide",
    "extern",
    "implemented_by",
]:
    rejects("lean_guard", f"token-{symbol}", "forbidden Lean token", lean, src + "\n" + symbol)
rejects("lean_guard", "imports", "Lean imports", lean, src + "\nimport Mathlib")
rejects(
    "lean_guard",
    "theorem-list",
    "theorem list",
    lean,
    src.replace("theorem squareBound", "theorem newName"),
)
rejects("lean_guard", "theorem-source", "theorem source", lean, src.replace("89013", "89014"))

# 7. Paper and bounds controls
tex = Path("paper/main.tex").read_text()
bounds = Path("bounds.tsv").read_text().splitlines()
for word in [
    "1.0290641700",
    "1.0290843479",
    "1.0290598173",
    "1.0290801965",
    "25.28653",
    "25.40818",
]:
    rejects("paper_bounds", f"bound-{word}", "paper-bounds", reconcile, tex.replace(word, "0"), src, bounds)
for word, tag in [
    ("Author and AI-Use", "disclosure"),
    ("Anders Houlberg", "identity"),
    ("1.02903", "comparison"),
    ("The enclosures overlap", "scope"),
    ("4585511666", "paper-pivot"),
]:
    rejects("paper_bounds", f"text-{tag}", tag, reconcile, tex.replace(word, "x"), src, bounds)
rejects("paper_bounds", "coverage", "coverage", reconcile, tex, src, bounds[:-1])
rejects("paper_bounds", "tick-order", "tick-order", reconcile, tex, src, [change(bounds[0], 4, 0), *bounds[1:]])
rejects(
    "paper_bounds",
    "endpoint-margin",
    "endpoint-margin",
    reconcile,
    tex,
    src,
    [change(bounds[0], 4, 10290737929), *bounds[1:]],
)

# 8. Exact expected case-ID set + per-family + total count assertion (zero assert statements)
EXPECTED_CASES = {
    "fault_harness": {"axis", "node", "trace", "flux", "overflow"},
    "source_a": {f"mut-{i}" for i in range(5)},
    "source_b": {f"mut-{i}" for i in range(5)},
    "a_index_matrix": {
        f"idx-{g}-{i}-{v}"
        for g in (4692, 5000)
        for i, v in [
            (0, "wrong"),
            (2, "1022"),
            (3, 9692 - g),
            (4, 4),
            (6, "0"),
            (7, 0),
            (20, 89013),
            (21, 89014),
            (22, -1),
            (22, 1),
            (23, 8217),
        ]
    }
    | {
        f"mat-{g}-{cid}"
        for g in (4692, 5000)
        for cid in ("size-short", "size-long", "header-k0", "body-bit", "other-law")
    },
    "exe_relabel": {f"{fam}-{g}" for g in (4692, 5000) for fam in ("A", "B")},
    "a_residual": {
        f"A{g}.{n}:{cid}"
        for g in (4692, 5000)
        for n in (8, 16)
        for cid in (
            [f"zone-{z}" for z in range(1, 6)]
            + [f"robin-{q}-{t}" for q, t in ((4, 4), (4, 5), (5, 5))]
            + [f"counts-{i}" for i in range(1, 12)]
            + [f"header-{i}" for i in range(1, 7)]
            + ["footer", "duplicate", "row-schema", "row-order", "row-val", "extra-unknown"]
        )
    },
    "b_pins": {
        f"B{g}.{ext}"
        for g in (4692, 5000)
        for ext in ("8", "16", "idx", "mat")
    },
    "b_index_matrix": {
        f"idx-{g}-{i}-{v}"
        for g in (4692, 5000)
        for i, v in [
            (0, "wrong"),
            (2, "1022"),
            (3, 9692 - g),
            (4, 4),
            (6, "0"),
            (7, 0),
            (12, 0),
            (16, 0),
            (20, 89013),
            (21, 89014),
            (22, 0),
            (23, 8243),
        ]
    }
    | {
        f"mat-{g}-{cid}"
        for g in (4692, 5000)
        for cid in ("size-short", "size-long", "header-k0", "header-src", "other-law")
    },
    "b_residual": {
        f"B{g}.{n}:{cid}"
        for g in (4692, 5000)
        for n in (8, 16)
        for cid in (
            [
                "equal-len-sub-2-9-1",
                "axial-robin-loss-5-5-25",
                "lateral-robin-loss-4-4-1",
                "row-order",
                "duplicate",
                "weight-zero-t1",
                "weight-neg-t1",
                "weight-pos-t0",
                "unused-slot-t0",
                "unused-slot-t6",
                "unused-slot-t9",
                "unknown-key",
                "row-schema",
                "wrong-k0",
                "wrong-gamma",
                "wrong-mesh-hdr",
                "wrong-mesh-arg",
                "wrong-src",
                "wrong-centre",
                "footer",
            ]
            + [f"zone-{z}" for z in range(1, 6)]
            + [f"robin-{q}-{t}" for q, t in ((4, 4), (4, 5), (5, 5))]
            + [f"counts-{i}" for i in range(1, 12)]
        )
    },
    "end_to_end_solver": {
        "b-matrix-xsec",
        "a-matrix-xsec",
        "b-geometry-tip",
        "b-residual-xsec-enclose",
        "b-residual-xsec",
    },
    "b_face_invariants": {"interface", "x-normal", "y-normal", "z-normal"},
    "lean_guard": {
        *(
            f"token-{s}"
            for s in (
                "sorry",
                "axiom",
                "unsafe",
                "Classical.choice",
                "admit",
                "native_decide",
                "extern",
                "implemented_by",
            )
        ),
        "imports",
        "theorem-list",
        "theorem-source",
    },
    "paper_bounds": {
        *(
            f"bound-{w}"
            for w in (
                "1.0290641700",
                "1.0290843479",
                "1.0290598173",
                "1.0290801965",
                "25.28653",
                "25.40818",
            )
        ),
        *(f"text-{t}" for t in ("disclosure", "identity", "comparison", "scope", "paper-pivot")),
        "coverage",
        "tick-order",
        "endpoint-margin",
    },
}

if set(observed) != set(EXPECTED_CASES):
    raise RuntimeError(f"family mismatch: {set(observed) ^ set(EXPECTED_CASES)}")
for family, exp_ids in EXPECTED_CASES.items():
    got_ids = observed[family]
    if got_ids != exp_ids:
        missing = sorted(exp_ids - got_ids)
        extra = sorted(got_ids - exp_ids)
        raise RuntimeError(f"{family} mismatch: missing={missing[:5]} extra={extra[:5]}")
    if len(got_ids) != EXPECTED_COUNTS[family]:
        raise RuntimeError(f"{family} count {len(got_ids)} != {EXPECTED_COUNTS[family]}")
if total != EXPECTED_TOTAL or sum(len(v) for v in observed.values()) != EXPECTED_TOTAL:
    raise RuntimeError(f"total {total} != {EXPECTED_TOTAL}")

print("PASS", total, "tagged rejections across", len(EXPECTED_COUNTS), "families, optimize =", sys.flags.optimize)
