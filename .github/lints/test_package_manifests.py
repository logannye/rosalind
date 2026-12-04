"""Exercise the public package-lint command against disposable copies of the actual manifest formats."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

LINTER = Path(__file__).with_name("package_manifests.py")
WASM = "crates/receipt-wasm/Cargo.toml"
CORE = "crates/receipt/Cargo.toml"
# Mutants use a frozen manifest vocabulary so a legitimate upstream version bump
# or alias cannot accidentally break the test author's string substitutions.
FIXTURE = {
    "Cargo.toml": """[workspace]
members = ["crates/receipt", "xtask"]
exclude = ["crates/receipt-wasm"]
[features]
[dependencies]
rust-htslib = "=0.44.1"
hts-sys = { version = "=2.2.0", default-features = false }
idna_adapter = "=1.2.0"
arrow-array = "=55.2.0"
arrow-schema = "=55.2.0"
arrow-ipc = { version = "=55.2.0", default-features = false }
arrow-select = "=55.2.0"
parquet = { version = "=55.2.0", features = ["arrow"] }
[build-dependencies]
jobserver = "=0.1.34"
""",
    WASM: """[workspace]
[package.metadata.wasm-pack.profile.release]
wasm-opt = false
""",
    CORE: """[dependencies]
blake3 = "=1.8.2"
""",
    "xtask/Cargo.toml": """[dependencies]
indexmap = "=2.7.1"
""",
}


class PackagingLint(unittest.TestCase):
    """Read diagnostics and exit codes as contributors and hosted CI see them."""

    def run_case(self, edits):
        """Apply a sequence of unique fixture substitutions, then invoke the unmodified production lint."""
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for path, contents in FIXTURE.items():
                dest = folder / path
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_text(contents)
            for path, old, new in edits:
                dest = folder / path
                raw = dest.read_text()
                self.assertEqual(1, raw.count(old), old)
                dest.write_text(raw.replace(old, new))
            return subprocess.run(
                [sys.executable, "-I", "-B", str(LINTER), "--root", tmp],
                capture_output=True,
                text=True,
                timeout=10,
            )

    def test_real_manifests(self):
        """The real repository must satisfy the same CLI, independent of the frozen mutation fixtures."""
        proc = subprocess.run(
            [sys.executable, "-I", "-B", str(LINTER)],
            capture_output=True,
            text=True,
            timeout=10,
        )
        self.assertEqual(0, proc.returncode, proc.stderr)

    def test_legacy_build_dependency_tables(self):
        """Cargo 2021 treats underscores as build deps, while dev-only dependencies may use native tools."""
        core = FIXTURE[CORE]
        for table in (
            "build_dependencies",
            "target.'cfg(unix)'.build_dependencies",
            "build-dependencies",
            "target.'cfg(unix)'.build-dependencies",
            "dev_dependencies",
            "target.'cfg(unix)'.dev-dependencies",
        ):
            with self.subTest(table=table):
                body = (
                    core
                    + f'\n[{table}]\ncurrent_native = {{ package="hts-sys", version="=2.2.0" }}\n'
                )
                result = self.run_case([(CORE, core, body)])
                if "build" in table:
                    self.assertEqual(1, result.returncode)
                    self.assertIn(
                        f"{CORE}:{len(body.splitlines())}: PKG003", result.stderr
                    )
                else:
                    self.assertEqual(0, result.returncode, result.stderr)

    def test_known_abi_pair_and_workspace_conflict(self):
        """Reject the documented incompatible native pair and literal member conflict; alternatives still pass."""
        sys_pin = (
            "Cargo.toml",
            'hts-sys = { version = "=2.2.0"',
            'hts-sys = { version = "=2.2.1"',
        )
        bad = self.run_case([sys_pin])
        self.assertIn("PKG004 avoid the incompatible rust-htslib", bad.stderr)
        self.assertEqual(1, bad.returncode)
        permitted = self.run_case([sys_pin, ("Cargo.toml", '"=0.44.1"', '"=0.45.0"')])
        self.assertEqual(0, permitted.returncode, permitted.stderr)
        for member, allowed in (("crates/receipt-wasm", False), ("crates/*", True)):
            result = self.run_case(
                [
                    (
                        "Cargo.toml",
                        'members = ["crates/receipt", "xtask"]',
                        f'members = ["{member}"]',
                    )
                ]
            )
            self.assertEqual(allowed, result.returncode == 0, result.stderr)
            if not allowed:
                self.assertIn("PKG001 remove the explicit", result.stderr)

    def test_rejects_observable_violations(self):
        """Each mutant changes parsed semantics and must identify the affected contract and its repair."""
        cases = [
            (
                "PKG001",
                "Cargo.toml",
                'exclude = ["crates/receipt-wasm"]',
                'exclude = ["other"]',
                "exclude crates/receipt-wasm",
            ),
            ("PKG001", WASM, "[workspace]", "# [workspace]", "give the wasm verifier"),
            (
                "PKG002",
                WASM,
                "wasm-opt = false",
                "wasm-opt = true",
                "set wasm-opt = false",
            ),
            (
                "PKG004",
                "Cargo.toml",
                'hts-sys = { version = "=2.2.0"',
                'hts-sys = { version = "2.2.0"',
                "exact =X.Y.Z",
            ),
            (
                "PKG004",
                "xtask/Cargo.toml",
                'indexmap = "=2.7.1"',
                'indexmap = "~2.7.1"',
                "exact =X.Y.Z",
            ),
            (
                "PKG005",
                "Cargo.toml",
                'parquet = { version = "=55.2.0"',
                'parquet = { version = "=54.2.0"',
                "align parquet",
            ),
            (
                "PKG005",
                "Cargo.toml",
                'arrow-ipc = { version = "=55.2.0"',
                'arrow-ipc = { version = "55.2.0"',
                "exact Cargo version",
            ),
        ]
        for code, name, old, new, remedy in cases:
            with self.subTest(code=code, name=name, old=old):
                result = self.run_case([(name, old, new)])
                self.assertEqual(result.returncode, 1)
                self.assertIn(f": {code} ", result.stderr)
                self.assertIn(remedy, result.stderr)
                self.assertIn(f"{name}:", result.stderr)

    def test_target_and_alias_dependency_has_an_editable_location(self):
        """A renamed native package in target-specific build dependencies still reaches the leaf crate."""
        original = FIXTURE[CORE]
        marker = """\n[target.'cfg(unix)'.build-dependencies]\nbackend = { package = "hts-sys", version = "2" }\n"""
        result = self.run_case([(CORE, original, original + marker)])
        self.assertEqual(1, result.returncode)
        self.assertIn(
            f"{CORE}:{len((original + marker).splitlines())}: PKG003", result.stderr
        )

    def test_valid_neighbors_pass(self):
        """Allow true development-only deps, aligned major upgrades, aliases and inherited exact requirements."""
        core = FIXTURE[CORE]
        edits = [
            (CORE, core, core + '\n[dev-dependencies]\nproptest = "1"\n'),
            (
                "Cargo.toml",
                'exclude = ["crates/receipt-wasm"]',
                'exclude = ["./crates/receipt-wasm/"]',
            ),
            (
                "Cargo.toml",
                'arrow-array = "=55.2.0"',
                'arrow_array_local = { package = "arrow-array", version = "=55.2.1" }',
            ),
            (
                "Cargo.toml",
                'parquet = { version = "=55.2.0"',
                'parquet = { version = "=55.1.0"',
            ),
            (
                "Cargo.toml",
                "[features]",
                '[workspace.dependencies]\nmap = { package = "indexmap", version = "=2.7.1" }\n\n[features]',
            ),
            ("xtask/Cargo.toml", 'indexmap = "=2.7.1"', "map = { workspace = true }"),
        ]
        for changes in ([], edits):
            with self.subTest(changed=bool(changes)):
                result = self.run_case(changes)
                self.assertEqual(0, result.returncode, result.stderr)

    def test_bad_toml_fails_without_a_traceback(self):
        """Malformed candidate syntax needs a repair diagnostic even before checking policy rules."""
        result = self.run_case([(WASM, "wasm-opt = false", "wasm-opt = 0x")])
        self.assertEqual(1, result.returncode)
        self.assertIn(f"{WASM}:", result.stderr)
        self.assertIn("PKG000", result.stderr)


if __name__ == "__main__":
    unittest.main()
