#!/usr/bin/env python3
"""Weekly job only: try the latest release of every checked crate.

Run it in a throwaway copy: it rewrites manifests and Cargo.lock. The weekly
job runs it in the runner's working copy, which is never committed.

A crate's *target* is the crate it is about: `check-foo` and `check-foo-fix`
check `foo`, and a fix crate names its target in `[package.metadata.rsv.fix]`.

1. In every check crate, and every fix crate that uses its target, the
   requirement of each dependency from crates.io becomes "*"; then
   `cargo update`. The fix crates are included because Cargo allows only one
   0.4.x of a crate in the workspace: a fix crate's "=0.4.1" would hold the
   check crate back too.
2. The other dependencies in those manifests (ndarray, nalgebra, ...) have to
   be the version that the target itself uses, or their types do not match, so
   they are set to that one. One the target does not use gets its committed
   requirement back.
3. Each target's version is compared with the newest release on crates.io. One
   that Cargo still holds back (for example a release that needs a newer Rust
   than rust-toolchain.toml) is listed, and weekly_compare.py reports it.

Prints a markdown table and writes the same rows as JSON. It stops with an
error if a requirement could not be rewritten, so no crate is skipped quietly.

Given the directory of a crate outside the workspace (outside.py), it does the same for
that crate alone, in its own workspace.

Usage: scripts/relax_pins.py [CRATE_DIR] OUT_JSON   (from the repository root)
"""

import json
import re
import subprocess
import sys
import tomllib
import urllib.request
from pathlib import Path

from outside import members

ANY = "*"


def requirements(manifest: dict) -> dict[str, str]:
    """The dependencies taken from crates.io, with their version requirement."""
    out = {}
    for section in ("dependencies", "dev-dependencies"):
        for name, spec in manifest.get(section, {}).items():
            if isinstance(spec, str):
                out[name] = spec
            elif "version" in spec:
                out[name] = spec["version"]
    return out


def target(manifest: dict) -> str | None:
    """The checked crate that this manifest depends on, or None for a crate
    that has none (the harness, a fix crate that stands on its own)."""
    package = manifest["package"]
    rsv = package.get("metadata", {}).get("rsv", {})
    is_check = rsv.get("role") == "check"
    if is_check:
        wanted = package["name"].removeprefix("check-").removesuffix("-fix")
    elif "fix" in rsv:
        wanted = rsv["fix"]["upstream"]
    else:
        return None
    for name in requirements(manifest):
        if name.replace("_", "-") == wanted.replace("_", "-"):
            return name
    if is_check:
        raise ValueError(f"{package['name']}: no dependency on the crate it checks, {wanted}")
    return None


def set_requirement(text: str, name: str, requirement: str) -> str:
    """`text` with the version requirement of dependency `name` replaced."""
    line = re.compile(
        rf'^({re.escape(name)}\s*=\s*(?:\{{[^}}\n]*?\bversion\s*=\s*)?)"[^"\n]*"', re.MULTILINE
    )
    new = line.sub(lambda m: f'{m[1]}"{requirement}"', text)
    if requirements(tomllib.loads(new)).get(name) != requirement:
        raise ValueError(f"cannot rewrite the version requirement of {name}")
    return new


def loosen(text: str) -> str:
    """A manifest that lets Cargo choose every release; unchanged if it has no target."""
    manifest = tomllib.loads(text)
    if target(manifest) is not None:
        for name in requirements(manifest):
            text = set_requirement(text, name, ANY)
    return text


def align(text: str, committed: str, used_by_target: dict[str, str]) -> str:
    """The loosened manifest `text` with every dependency but the target set to
    the version the target uses, or else to its requirement in `committed`."""
    manifest = tomllib.loads(committed)
    main_crate = target(manifest)
    for name, requirement in requirements(manifest).items():
        if name != main_crate:
            version = used_by_target.get(name)
            text = set_requirement(text, name, f"={version}" if version else requirement)
    return text


def resolved(metadata: dict) -> dict[str, dict[str, tuple[str, dict[str, str]]]]:
    """From `cargo metadata`: workspace crate -> dependency -> (its version,
    the versions of its own dependencies)."""
    package = {p["id"]: p for p in metadata["packages"]}
    node = {n["id"]: n["dependencies"] for n in metadata["resolve"]["nodes"]}

    def versions(ids: list[str]) -> dict[str, str]:
        return {package[i]["name"]: package[i]["version"] for i in ids}

    return {
        package[member]["name"]: {
            package[i]["name"]: (package[i]["version"], versions(node[i])) for i in node[member]
        }
        for member in metadata["workspace_members"]
    }


def newest(index: str) -> tuple[str, str | None]:
    """The highest release in a crates.io index file that is neither yanked nor
    a pre-release, and the Rust version it asks for."""
    releases = [json.loads(line) for line in index.splitlines()]
    normal = [r for r in releases if not r["yanked"] and re.fullmatch(r"[\d.]+(\+.*)?", r["vers"])]
    best = max(normal, key=lambda r: [int(n) for n in r["vers"].split("+")[0].split(".")])
    return best["vers"], best.get("rust_version")


def index_url(name: str) -> str:
    """https://doc.rust-lang.org/cargo/reference/registry-index.html#index-files"""
    n = name.lower()
    folder = str(len(n)) if len(n) < 3 else f"3/{n[0]}" if len(n) == 3 else f"{n[:2]}/{n[2:4]}"
    return f"https://index.crates.io/{folder}/{n}"


def table(rows: list[dict]) -> str:
    out = ["| Checked crate | Committed | Tried | Newest |", "|---|---|---|---|"]
    for r in rows:
        held = r["tried"] != r["newest"]
        rust = f" (needs Rust {r['rust']})" if held and r["rust"] else ""
        note = f"{r['newest']}{rust}, **not tried**" if held else r["newest"]
        out.append(f"| `{r['crate']}` | {r['committed']} | {r['tried']} | {note} |")
    return "\n".join(out)


def cargo(root: Path, *args: str) -> str:
    run = subprocess.run(["cargo", *args], cwd=root, stdout=subprocess.PIPE, text=True, check=True)
    return run.stdout


def main(argv: list[str]) -> int:
    root = Path(__file__).resolve().parent.parent
    *crate_dir, out_json = argv
    if crate_dir:
        root /= crate_dir[0]
    manifests = [root / m / "Cargo.toml" for m in ([""] if crate_dir else members(root))]
    committed = {path: path.read_text() for path in manifests}
    for path, text in committed.items():
        path.write_text(loosen(text))
    cargo(root, "update", "-q")
    tree = resolved(json.loads(cargo(root, "metadata", "--format-version=1")))
    for path, text in committed.items():
        manifest = tomllib.loads(text)
        if (name := target(manifest)) is not None:
            _, used = tree[manifest["package"]["name"]][name]
            path.write_text(align(path.read_text(), text, used))
    tree = resolved(json.loads(cargo(root, "metadata", "--format-version=1")))
    rows = {}
    for text in committed.values():
        manifest = tomllib.loads(text)
        name = target(manifest)
        if name is None or name in rows:
            continue
        with urllib.request.urlopen(index_url(name), timeout=60) as answer:
            version, rust = newest(answer.read().decode())
        rows[name] = {
            "crate": name,
            "committed": requirements(manifest)[name].lstrip("="),
            "tried": tree[manifest["package"]["name"]][name][0],
            "newest": version,
            "rust": rust,
        }
    ordered = sorted(rows.values(), key=lambda r: r["crate"])
    Path(out_json).write_text(json.dumps(ordered, indent=1) + "\n")
    print(table(ordered))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
