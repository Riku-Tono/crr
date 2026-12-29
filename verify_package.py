#!/usr/bin/env python3
"""Verify the release files, run 18 tests and reproduce all five CRR records."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parent
CALCULATIONS = [
    ("annual_crr_fisher.py", "results.json"),
    ("solar_crr_parameter_fisher.py", "solar_parameter_results.json"),
    ("differential_spectroscopy_survival.py", "differential_survival_results.json"),
    ("bias_transfer_map.py", "bias_transfer_results.json"),
    ("instrument_basis_audit.py", "instrument_basis_results.json"),
]


def check_files() -> None:
    manifest = (ROOT / "MANIFEST_SHA256.txt").read_text(encoding="utf-8")
    entries = manifest.splitlines()
    if not entries:
        raise ValueError("Empty SHA-256 manifest")
    for line in entries:
        digest, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if not path.is_relative_to(ROOT) or not path.is_file():
            raise ValueError(f"Missing or invalid file: {name}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch: {name}")
    print(f"SHA-256: {len(entries)} files verified", flush=True)


def scientific_record(path: Path) -> dict:
    record = json.loads(path.read_text(encoding="utf-8"))
    # The original files record Windows paths. Match separators on other systems.
    record["input"] = record["input"].replace("\\", "/")
    if path.name == "results.json":
        record.pop("runtime_seconds", None)
    return record


def main() -> int:
    os.chdir(ROOT)
    check_files()
    suite = unittest.defaultTestLoader.discover(str(ROOT), pattern="test_*.py")
    result = unittest.TextTestRunner(stream=sys.stdout, verbosity=2).run(suite)
    if not result.wasSuccessful() or result.testsRun != 18 or result.skipped:
        print("Expected 18 passing tests with no skips.", file=sys.stderr)
        return 1

    with tempfile.TemporaryDirectory(prefix="crr_verify_") as tmp:
        for script, name in CALCULATIONS:
            generated = Path(tmp) / name
            subprocess.run(
                [sys.executable, "-B", "-X", "utf8", script, "--output", str(generated)],
                cwd=ROOT,
                check=True,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
                stdout=subprocess.DEVNULL,
            )
            if scientific_record(generated) != scientific_record(ROOT / name):
                print(f"MISMATCH: {name} (see REPRODUCIBILITY.md)", file=sys.stderr)
                return 1
            print(f"MATCH: {name}", flush=True)

    print("PACKAGE VERIFICATION: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
