#!/usr/bin/env python3
"""Reproduce the arithmetic and interval certificates for the width-two result."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def main():
    if not __debug__:
        raise RuntimeError("Assertions must remain enabled; do not use python -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    output = root / "verification_replay"
    output.mkdir(exist_ok=True)
    sums = root / "SHA256SUMS"
    checked = 0
    if sums.exists():
        for line in sums.read_text().splitlines():
            digest, name = line.split("  ", 1)
            assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest, name
            checked += 1
        print(f"Verified {checked} distributed file hashes.", flush=True)

    commands = []

    def run(label, *arguments):
        print(f"Running {label}...", flush=True)
        completed = subprocess.run(
            [sys.executable, *map(str, arguments)], cwd=root,
            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        )
        (output / f"{label}.log").write_text(completed.stdout)
        if completed.returncode:
            print(completed.stdout)
            raise RuntimeError(f"{label} failed with exit code {completed.returncode}")
        commands.append({"check": label, "exit_code": 0})
        print(f"Passed {label}.", flush=True)

    run("elementary_all_large_ranks", root / "analytic/self_contained_sign_certificate.py")
    run("rank64_384", root / "diagnostics/certify_counterexample.py",
        "--precision", 384, "--output", output / "counterexample_384.json")
    if args.full:
        run("rank64_768", root / "diagnostics/certify_counterexample.py",
            "--precision", 768, "--output", output / "counterexample_768.json")
        run("exact_weyl_4_to_8", root / "diagnostics/weyl_width_two.py",
            "--ranks", 4, 5, 6, 7, 8, "--output", output / "weyl")
        for n in range(4, 9):
            name = f"weyl_coefficients_n{n}.json"
            original = json.loads((root / "diagnostics" / name).read_text())
            regenerated = json.loads((output / "weyl" / name).read_text())
            assert original == regenerated, name
        run("numeric_against_exact_weyl", root / "diagnostics/verify_numeric_against_weyl.py")

    report = {"status": "passed", "full": args.full,
              "distributed_hashes_checked": checked, "executed": commands}
    (output / "verification_result.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
