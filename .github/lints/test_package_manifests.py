"""Exercise the public package-lint command against disposable copies of the actual manifest formats."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

LINTER = Path(__file__).with_name("package_manifests.py")
ROOT = LINTER.resolve().parents[2]
WASM = "crates/receipt-wasm/Cargo.toml"
CORE = "crates/receipt/Cargo.toml"
FILES = ("Cargo.toml", WASM, CORE, "xtask/Cargo.toml")


class PackagingLint(unittest.TestCase):
    """Read diagnostics and exit codes as contributors and hosted CI see them."""

    def run_case(self, edits):
        """Apply a sequence of unique fixture substitutions, then invoke the unmodified production lint."""
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for path in FILES:
                dest = folder / path
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes((ROOT / path).read_bytes())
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
        original = (ROOT / CORE).read_text()
        marker = """\n[target.'cfg(unix)'.build-dependencies]\nbackend = { package = "hts-sys", version = "2" }\n"""
        result = self.run_case([(CORE, original, original + marker)])
        self.assertEqual(1, result.returncode)
        self.assertIn(
            f"{CORE}:{len((original + marker).splitlines())}: PKG003", result.stderr
        )

    def test_valid_neighbors_pass(self):
        """Allow true development-only deps, aligned major upgrades, aliases and inherited exact requirements."""
        core = (ROOT / CORE).read_text()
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
