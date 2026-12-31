"""Mutate private copies. A control passes only on its designated tag."""

from pathlib import Path
import hashlib, shutil, subprocess, sys, tempfile
from check_paper_bounds import reconcile, lean, need

sys.path.insert(0, str(Path.cwd()))
from a.endpoint import accepted, rows, cross_rows, evaluate, evaluate_shift, check_source
from b.balls import (
    check_index as b_check_index,
    check_cross as b_check_cross,
    check_source as b_check_source,
    enclose as b_enclose,
    enclose_shift as b_enclose_shift,
    read as b_read,
)

scratch = Path(sys.argv[1])
a_pins = {name: d for d, name in map(str.split, Path("a/pins").read_text().splitlines())}
src_hash = hashlib.sha256(Path("SOURCE.md").read_bytes()).hexdigest()

EXPECTED_COUNTS = {
    "fault_harness": 5,
    "source_a": 5,
    "source_b": 5,
    "a_index_matrix": 36,
    "exe_relabel": 4,
    "reserved_inertia": 4,
    "a_residual": 124,
    "a_cross": 12,
    "b_pins": 9,
    "b_index_matrix": 38,
    "b_residual": 156,
    "b_cross": 10,
    "shift_bounds": 18,
    "end_to_end_solver": 5,
    "b_face_invariants": 4,
    "lean_guard": 12,
    "paper_bounds": 16,
}
EXPECTED_TOTAL = sum(EXPECTED_COUNTS.values())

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

# 3. A & B reserved-energy index/matrix semantic controls, relabeling, and residual controls
for g in [4692, 5000]:
    other = 9692 - g

    # A index & matrix (reserved schema: 25 tokens)
    mat = record(f"A{g}.mat")
    idx = record(f"A{g}.idx")
    accepted(idx, mat, g, a_pins)
    for i, value, tag in [
        (0, "wrong", "index-schema"),
        (2, "full", "index-schema"),
        (3, "1022", "k0"),
        (4, other, "gamma"),
        (5, 4, "index-mesh"),
        (7, "0", "index-source"),
        (8, 0, "index-counts"),
        (21, 89013, "inertia"),
        (22, 89014, "inertia"),
        (23, -1, "pivot-or-front"),
        (23, 1, "pivot-digest"),
        (24, 8217, "pivot-or-front"),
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
        ("header-unreserved", mat.replace(b"reserved ", b"", 1), "matrix-header"),
        ("body-bit", mat[:-1] + bytes([mat[-1] ^ 1]), "matrix-digest"),
        ("other-law", record(f"A{other}.mat"), "matrix-header"),
    ]:
        rejects("a_index_matrix", f"mat-{g}-{cid}", tag, accepted, idx, data, g, a_pins)

    # B index & matrix (post-pin semantic controls, reserved schema: 25 tokens)
    b_mat = record(f"B{g}.mat")
    b_idx = record(f"B{g}.idx")
    if b_check_index(b_idx, b_mat, g, src_hash) != (1021, g):
        raise RuntimeError(f"valid B index check failed for {g}")
    for i, value, tag in [
        (0, "wrong", "B-binding"),
        (2, "full", "B-binding"),
        (3, "1022", "B-binding"),
        (4, other, "B-binding"),
        (5, 4, "B-binding"),
        (7, "0", "B-binding"),
        (8, 0, "B-geometry"),
        (13, 0, "B-geometry"),
        (17, 0, "B-geometry"),
        (21, 89013, "B-index"),
        (22, 89014, "B-index"),
        (23, 0, "B-border"),
        (24, 8243, "B-index"),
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
        ("header-unreserved", b_mat.replace(b"reserved ", b"", 1), "B-form"),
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
        b_valid, _ = b_enclose(b_raw, g, 1021, n, src_hash)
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

# 3b. Reserved-boundary-energy end-to-end negative controls (re-inserting fast-group Robin MUST fail matrix-content!)
a_unres = scratch / "unreserved_a_matrix.py"
if not a_unres.exists():
    s = Path("a/matrix.py").read_text()
    old = "B = g / u * sq(I[j + 7])"
    if old not in s:
        raise RuntimeError("reserved marker missing in a/matrix.py")
    a_unres.write_text(s.replace(old, "B = g / u * (k * sq(I[j]) + sq(I[j + 7]))", 1))

b_unres = scratch / "unreserved_b_matrix.py"
if not b_unres.exists():
    s = Path("b/matrix.py").read_text()
    old = "            if base != 0:"
    if old not in s:
        raise RuntimeError("reserved marker missing in b/matrix.py")
    b_unres.write_text(s.replace(old, "            if True:", 1))

for g in [4692, 5000]:
    amat_bad = scratch / f"unres_A{g}.mat"
    subprocess.run([sys.executable, "-O", "-B", str(a_unres), str(g), str(amat_bad)], check=True)
    reject_exe("reserved_inertia", f"A-unreserved-{g}", "matrix-content", scratch / "A.idx", str(g), amat_bad)
    bmat_bad = scratch / f"unres_B{g}.mat"
    subprocess.run([sys.executable, "-O", "-B", str(b_unres), str(g), str(bmat_bad)], check=True)
    reject_exe("reserved_inertia", f"B-unreserved-{g}", "matrix-content", scratch / "B.idx", str(g), bmat_bad)

# 3c. Cross-law boundary record negative controls (A and B)
ac_raw = record("Across.16")
ac_lines = ac_raw.decode().splitlines()
ac_vals = cross_rows(ac_raw, 1021, 4692, 5000, 16, a_pins)
for cid, new_lines, tag in [
    ("schema", [change(ac_lines[0], 1, "B"), *ac_lines[1:]], "cross-schema"),
    ("binding-k", [change(ac_lines[0], 2, 1022), *ac_lines[1:]], "cross-binding"),
    ("binding-g", [change(ac_lines[0], 3, 5000), *ac_lines[1:]], "cross-binding"),
    ("source", [change(ac_lines[0], 6, "0" * 64), *ac_lines[1:]], "cross-source"),
    ("counts-lat", [ac_lines[0], change(ac_lines[1], 1, 0), *ac_lines[2:]], "cross-counts"),
    ("counts-ax", [ac_lines[0], change(ac_lines[1], 2, 0), *ac_lines[2:]], "cross-counts"),
    ("footer", ac_lines[:-1], "cross-footer"),
    ("robin-missing", [s for s in ac_lines if not s.startswith("row 5 5 ")], "cross-robin"),
    ("duplicate", ac_lines[:3] + ac_lines[2:], "cross-duplicate"),
    ("row-schema", ac_lines[:2] + [ac_lines[2] + " 0"] + ac_lines[3:], "cross-row-schema"),
    ("row-order", ac_lines[:2] + [ac_lines[3], ac_lines[2]] + ac_lines[4:], "cross-row-order"),
    ("digest", ac_lines[:2] + [change(ac_lines[2], 4, "0")] + ac_lines[3:], "cross-digest"),
]:
    rejects("a_cross", cid, tag, cross_rows, payload(new_lines), 1021, 4692, 5000, 16, a_pins)

bc_raw = record("Bcross.16")
bc_lines = bc_raw.decode().splitlines()
bc_vals = b_check_cross(bc_raw, 1021, 4692, 5000, 16, src_hash)
for cid, new_lines, tag in [
    ("schema", [change(bc_lines[0], 1, "A"), *bc_lines[1:]], "B-cross-header"),
    ("binding-k", [change(bc_lines[0], 2, 1022), *bc_lines[1:]], "B-cross-header"),
    ("binding-gp", [change(bc_lines[0], 4, 4692), *bc_lines[1:]], "B-cross-header"),
    ("source", [change(bc_lines[0], 6, "0" * 64), *bc_lines[1:]], "B-cross-header"),
    ("counts-lat", [bc_lines[0], change(bc_lines[1], 1, 0), *bc_lines[2:]], "B-cross-counts"),
    ("counts-ax", [bc_lines[0], change(bc_lines[1], 2, 0), *bc_lines[2:]], "B-cross-counts"),
    ("footer", bc_lines[:-1], "B-cross-header"),
    ("robin-missing", [s for s in bc_lines if not s.startswith("row 5 5 ")], "B-cross-robin"),
    ("duplicate", bc_lines[:3] + bc_lines[2:], "B-cross-duplicate"),
    ("row-order", bc_lines[:2] + [bc_lines[3], bc_lines[2]] + bc_lines[4:], "B-cross-row-order"),
]:
    rejects("b_cross", cid, tag, b_check_cross, payload(new_lines), 1021, 4692, 5000, 16, src_hash)

# 3d. Quantitative shift self-consistency & threshold negative controls (A, B, and bounds.tsv)
c4, t4 = rows(record("A4692.16"), 1021, 4692, 16, a_pins)
r4, s4 = evaluate(16, c4, 4692, 1021, t4)
c5, t5 = rows(record("A5000.16"), 1021, 5000, 16, a_pins)
r5, s5 = evaluate(16, c5, 5000, 1021, t5)
br4, bs4 = b_enclose(record("B4692.16"), 4692, 1021, 16, src_hash)
br5, bs5 = b_enclose(record("B5000.16"), 5000, 1021, 16, src_hash)

rejects("shift_bounds", "a-cross-self", "cross-self", evaluate_shift, 1021, 4692, 5000, r4, s4, r5, s5, (ac_vals[0], ac_vals[1] + 1, ac_vals[2]))
rejects("shift_bounds", "a-shift-positive", "shift-positive", evaluate_shift, 1021, 4692, 5000, r4, s4, r5, s5, (ac_vals[0] / 3, ac_vals[1], ac_vals[2]))
rejects("shift_bounds", "a-shift-threshold", "shift-threshold", evaluate_shift, 1021, 4692, 5000, r4, s4, r5, s5, (ac_vals[0] - 1, ac_vals[1], ac_vals[2]))
rejects("shift_bounds", "b-cross-self", "B-cross-self", b_enclose_shift, 1021, 4692, 5000, br4, bs4, br5, bs5, (bc_vals[0], bc_vals[1] + 1, bc_vals[2]))
rejects("shift_bounds", "b-shift-positive", "B-shift-positive", b_enclose_shift, 1021, 4692, 5000, br4, bs4, br5, bs5, (bc_vals[0] / 3, bc_vals[1], bc_vals[2]))
rejects("shift_bounds", "b-shift-threshold", "B-shift-threshold", b_enclose_shift, 1021, 4692, 5000, br4, bs4, br5, bs5, (bc_vals[0] - 1, bc_vals[1], bc_vals[2]))

# 4. Separate B hash-pin truncation tests (now includes Bcross.16 = 9 files)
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
rejects("lean_guard", "autoImplicit", "autoImplicit", lean, src.replace("set_option autoImplicit false", ""))
rejects(
    "lean_guard",
    "theorem-list",
    "theorem list",
    lean,
    src.replace("theorem squareBound", "theorem newName"),
)
rejects("lean_guard", "theorem-source", "theorem source", lean, src.replace("89013", "89014"))

# 7. Paper, bounds, and shift-row reconciliation controls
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
    ("0.1517073", "paper-shift"),
    ("1.517073\\times 10^{-6}", "paper-shift"),
    ("Author and AI-Use", "disclosure"),
    ("Anders Houlberg", "identity"),
    ("1.02903", "comparison"),
    ("overlap by", "scope"),
    ("4186884278", "paper-pivot"),
]:
    rejects("paper_bounds", f"text-{tag}-{word[:6]}", tag, reconcile, tex.replace(word, "x"), src, bounds)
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

# Shift-row field tamper controls on bounds.tsv via reconcile
srow = bounds[4]
for cid, idx_pos, val, tag in [
    ("schema", 0, "bad", "shift-schema"),
    ("binding-klo", 4, 10290641701, "shift-binding"),
    ("binding-kplo", 5, 10290598174, "shift-binding"),
    ("energy-ep", 11, 100680544227615613, "shift-energy"),
    ("energy-ex", 12, 105693906475980541, "shift-energy"),
    ("trace-rp", 13, 6531358513003801, "shift-trace"),
    ("trace-rx", 14, 6640253808982424, "shift-trace"),
    ("radicand-w", 18, 71384346535603367, "shift-radicand"),
    ("fast-lb", 19, 22760207817660503, "shift-positive"),
    ("denom-ub", 20, 475511466306757407223, "shift-denom"),
    ("shift-margin", 6, 1517074, "shift-margin"),
    ("shift-threshold", 6, 1500000, "shift-threshold"),
]:
    rejects("shift_bounds", f"row-{cid}", tag, reconcile, tex, src, [*bounds[:4], change(srow, idx_pos, val)])

# 8. Exact per-family and total count verification
for family, expected in EXPECTED_COUNTS.items():
    got = len(observed[family])
    need(got == expected, f"count mismatch for {family}: got {got}, expected {expected}")
need(total == EXPECTED_TOTAL, f"total count mismatch: got {total}, expected {EXPECTED_TOTAL}")
print(f"PASS {total} tagged rejections across {len(EXPECTED_COUNTS)} families, optimize = {sys.flags.optimize}")
