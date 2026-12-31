"""Fail closed on inventory, tool pins and export coverage."""

import hashlib
import json
import shutil
import sys
from pathlib import Path
from check_paper_bounds import THEOREMS, lean, need


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory():
    root = Path(".")
    files = sorted(p for p in root.rglob("*") if p.parts[0] != ".git")
    need(
        all(not p.is_symlink() and (p.is_file() or p.is_dir()) for p in files),
        "special file",
    )
    need(
        [str(p) for p in files if p.is_dir()]
        == ["a", "audit", "b", "generator", "lean", "paper", "records", "witness"],
        "directories",
    )
    body = "".join(
        f"{sha(p)}  {p}\n" for p in files if p.is_file() and str(p) != "MANIFEST.sha256"
    )
    return body.encode("utf-8")


def pins():
    tools = Path("tools.tsv").read_text().splitlines()
    need(
        [row.split()[0] for row in tools]
        == ["lean", "lake", "leanchecker", "leanexport", "nanoda_bin", "con-ron"],
        "tools",
    )
    for row in tools:
        tool, version, digest = row.split()
        binary = shutil.which(tool)
        need(binary and sha(Path(binary)) == digest, tool + " version/hash " + version)
    need(
        Path("lean-toolchain").read_text().strip() == "leanprover/lean4:v4.36.0",
        "toolchain",
    )
    lean(Path("Enclosure.lean").read_text())


def exported():
    names = {0: ""}
    axioms = set()
    found = set()
    with Path("core.ndjson").open() as stream:
        for line in stream:
            obj = json.loads(line)
            if "in" in obj:
                part = obj.get("str", obj.get("num"))
                names[obj["in"]] = (
                    names[part["pre"]] + "." + str(part.get("str", part.get("i")))
                ).lstrip(".")
            if "axiom" in obj:
                axioms.add(names[obj["axiom"]["name"]])
            if "thm" in obj:
                found.add(names[obj["thm"]["name"]])
    need(axioms == {"propext", "Quot.sound"}, "axioms")
    need(all("Enclosure." + s in found for s in THEOREMS), "export")
    print(f"PASS export of {len(THEOREMS)} targets, only propext and Quot.sound")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "freeze":
        sys.stdout.buffer.write(inventory())
    elif mode == "manifest":
        path = Path("MANIFEST.sha256")
        need(inventory() == path.read_bytes(), "inventory or digest mismatch")
        print("PASS manifest", sha(path))
    elif mode == "pins":
        pins()
    elif mode == "export":
        exported()
    else:
        raise ValueError(mode)
