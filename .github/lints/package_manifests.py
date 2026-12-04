#!/usr/bin/env python3
"""Check the manifest contracts shared by the native package, browser verifier and maintainer tooling."""

import argparse
import fnmatch
from pathlib import Path
import re
import sys
import tomllib

ROOT = Path(__file__).resolve().parents[2]
WASM = "crates/receipt-wasm"
RECEIPT = "crates/receipt/Cargo.toml"
ARROW = ("arrow-array", "arrow-schema", "arrow-ipc", "arrow-select", "parquet")
PINS = {
    "Cargo.toml": {
        "dependencies": ("rust-htslib", "hts-sys", "idna_adapter"),
        "build-dependencies": ("jobserver",),
    },
    "xtask/Cargo.toml": {"dependencies": ("indexmap",)},
}
EXACT = re.compile(r"=\s*(\d+)\.(\d+)\.(\d+)(?:-[\w.-]+)?(?:\+[\w.-]+)?", re.ASCII)


def value_at(data, parts):
    """A missing table is reported at the affected contract instead of crashing on an incomplete edit."""
    for part in parts:
        if not isinstance(data, dict):
            return None
        data = data.get(part)
    return data


def source_line(lines, table, key):
    """Find the human edit location for conventional TOML tables and fall back to the table or file header."""
    location, current = 1, ()
    for number, line in enumerate(lines, 1):
        match = re.match(r"^\s*\[([^\[\]]+)\]\s*(?:#.*)?$", line)
        if match:
            try:
                header = tomllib.loads(line + "\n__pkg_location__ = true")
            except tomllib.TOMLDecodeError:
                current = ()
                continue
            parts = []
            while isinstance(header, dict) and "__pkg_location__" not in header:
                component, header = next(iter(header.items()))
                parts.append(component)
            current = tuple(parts)
            if current == tuple(table):
                location = number
        elif (
            current == tuple(table)
            and key
            and re.match(r"^\s*['\"]?" + re.escape(key) + r"['\"]?\s*=", line)
        ):
            return number
    return location


def resolved(name, spec, shared):
    """Cargo inheritance uses the workspace key; resolve it before inspecting the upstream dependency."""
    if isinstance(spec, dict) and spec.get("workspace") is True:
        spec = (shared or {}).get(name)
    if isinstance(spec, dict):
        return spec.get("package", name), spec.get("version")
    return name, spec


def dependency(table, package, shared):
    """Find a direct dependency by Cargo package name even when the local key is an alias."""
    matches = []
    for name, spec in (table or {}).items():
        upstream, version = resolved(name, spec, shared)
        if upstream == package:
            matches.append((name, version))
    if len(matches) == 1:
        return matches[0]
    return package, None


def check(root):
    """Compare checked-in declarations, independently of comments, registries, Cargo or native builds."""
    docs, lines, issues = {}, {}, []
    paths = list(PINS) + [RECEIPT, WASM + "/Cargo.toml"]
    for path in paths:
        try:
            raw = (root / path).read_text(encoding="utf-8")
            docs[path] = tomllib.loads(raw)
            lines[path] = raw.splitlines()
        except (OSError, UnicodeError, tomllib.TOMLDecodeError) as exc:
            issues.append(
                f"{path}:{getattr(exc, 'lineno', 1)}: PKG000 restore a readable, valid TOML manifest ({exc})"
            )
    if issues:
        return issues

    def report(path, table, key, code, fix):
        """Keep diagnostics aligned with the manifest that the next contributor needs to edit."""
        issues.append(f"{path}:{source_line(lines[path], table, key)}: {code} {fix}")

    root_doc = docs["Cargo.toml"]
    shared = value_at(root_doc, ("workspace", "dependencies"))
    exclusions = value_at(root_doc, ("workspace", "exclude"))
    if not isinstance(exclusions, list) or not any(
        isinstance(p, str)
        and fnmatch.fnmatchcase(WASM, p.removeprefix("./").rstrip("/"))
        for p in exclusions
    ):
        report(
            "Cargo.toml",
            ("workspace",),
            "exclude",
            "PKG001",
            f"exclude {WASM} from the native workspace",
        )
    members = value_at(root_doc, ("workspace", "members")) or []
    if any(isinstance(m, str) and Path(m).as_posix() == WASM for m in members):
        report(
            "Cargo.toml",
            ("workspace",),
            "members",
            "PKG001",
            f"remove the explicit {WASM} member; Cargo gives literal membership precedence over exclusion",
        )
    wasm_doc = docs[WASM + "/Cargo.toml"]
    if not isinstance(wasm_doc.get("workspace"), dict) or "workspace" in wasm_doc.get(
        "package", {}
    ):
        report(
            WASM + "/Cargo.toml",
            ("workspace",),
            None,
            "PKG001",
            "give the wasm verifier its own [workspace]; remove package.workspace redirection",
        )
    profile = ("package", "metadata", "wasm-pack", "profile", "release")
    if value_at(wasm_doc, (*profile, "wasm-opt")) is not False:
        report(
            WASM + "/Cargo.toml",
            profile,
            "wasm-opt",
            "PKG002",
            "set wasm-opt = false for the canonical release bundle",
        )

    # Cargo can hide a normal or build dependency under a target condition or an alternate package name.
    receipt = docs[RECEIPT]
    sections = [((), receipt)] + [
        (("target", t), v) for t, v in receipt.get("target", {}).items()
    ]
    for prefix, group in sections:
        # Cargo 2021 also recognizes the historical underscore spelling at both scopes.
        for kind in ("dependencies", "build-dependencies", "build_dependencies"):
            for name, spec in group.get(kind, {}).items():
                package, _ = resolved(name, spec, shared)
                if package != "blake3":
                    report(
                        RECEIPT,
                        prefix + (kind,),
                        name,
                        "PKG003",
                        f"move {name} outside the offline receipt core; its only direct production/build dependency is blake3",
                    )

    for path, groups in PINS.items():
        for kind, names in groups.items():
            for package in names:
                name, version = dependency(
                    value_at(docs[path], (kind,)), package, shared
                )
                if not isinstance(version, str) or not EXACT.fullmatch(version.strip()):
                    report(
                        path,
                        (kind,),
                        name,
                        "PKG004",
                        f"give {package} a direct exact =X.Y.Z compatibility pin and qualify upgrades on the affected target",
                    )

    abi_names = ("rust-htslib", "hts-sys")
    abi = [dependency(root_doc.get("dependencies"), n, shared) for n in abi_names]
    versions = [
        v.strip().removeprefix("=").strip().split("+")[0]
        if isinstance(v, str)
        else None
        for _, v in abi
    ]
    if versions == ["0.44.1", "2.2.1"]:
        report(
            "Cargo.toml",
            ("dependencies",),
            abi[1][0],
            "PKG004",
            "avoid the incompatible rust-htslib 0.44.1 / hts-sys 2.2.1 ABI pair; use the qualified 2.2.0 pin or qualify a new pair on macOS arm64",
        )

    majors = {}
    for package in ARROW:
        name, version = dependency(root_doc.get("dependencies"), package, shared)
        match = EXACT.fullmatch(version.strip()) if isinstance(version, str) else None
        if not match:
            report(
                "Cargo.toml",
                ("dependencies",),
                name,
                "PKG005",
                f"give {package} an exact Cargo version in the Arrow/Parquet family",
            )
        else:
            majors[package] = (name, match[1])
    if "arrow-schema" in majors:
        for package, (name, major) in majors.items():
            if major != majors["arrow-schema"][1]:
                report(
                    "Cargo.toml",
                    ("dependencies",),
                    name,
                    "PKG005",
                    f"align {package} to the pinned arrow-schema major or qualify a coordinated upgrade",
                )
    return issues


def main():
    """Run the same read-only check on the project or an isolated fixture selected by a test."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args()
    try:
        issues = check(args.root)
    except (AttributeError, TypeError) as error:
        print(
            f"Cargo.toml:1: PKG000 restore a valid Cargo manifest table shape ({error})",
            file=sys.stderr,
        )
        return 1
    if issues:
        print("\n".join(issues), file=sys.stderr)
        print(
            "After repairing the manifests, rerun python3 -I -B .github/lints/package_manifests.py",
            file=sys.stderr,
        )
    else:
        print("Package manifest contracts passed (PKG001–PKG005).")
    return int(bool(issues))


if __name__ == "__main__":
    sys.exit(main())
