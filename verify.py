"""Audit the distribution or regenerate all its mathematical certificates."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent


def integrity():
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        wanted, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != wanted:
            raise ValueError(f"Digest mismatch for {name}")


def run(script, *args, quiet=False):
    print(f"Running {script.name}", flush=True)
    subprocess.run([sys.executable, str(script), *map(str, args)], cwd=script.parent,
                   check=True, stdout=subprocess.DEVNULL if quiet else None)


def check_diagnostics(w):
    original = json.loads((w / "diagnostics/real_sign_large_ranks.json").read_text())
    new_file = w / "verification_replay/large_ranks.json"
    run(w / "diagnostics/real_sign_diagnostic.py", "--ranks", 64, 96, 128,
        "--precision", 384, "--output", new_file, quiet=True)
    new = json.loads(new_file.read_text())
    assert len(original) == len(new) == 6
    ctx.prec = 512
    for i, (before, after) in enumerate(zip(original, new)):
        assert before["n"] == after["n"] == (64, 96, 128)[i // 2]
        assert before["sign"] == after["sign"] == (-1, 1)[i % 2]
        for key in ("x", "ascending", "descending", "normalized_endpoint", "normalized_full_value"):
            assert arb(before[key]).overlaps(arb(after[key]))
    print("All six supplementary endpoint evaluations agree.")


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Regenerate all comparisons and contours")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    integrity()
    # Several historical scripts write reports beside their inputs.
    with TemporaryDirectory(prefix="weng-") as temp:
        work = Path(temp)
        for folder in ("end-parabolic", "width-two", "audit"):
            shutil.copytree(ROOT / folder, work / folder,
                            ignore=shutil.ignore_patterns("reproduced", "verification_replay", "__pycache__"))
        e, w = work / "end-parabolic", work / "width-two"
        proof = e / "multiquadratic_proof"
        run(e / "verify_multiquadratic.py", "--audit-saved")
        run(work / "audit/check_inputs.py")
        run(proof / "contours/verify_contour_outputs.py", quiet=True)
        run(proof / "contours/verify_evaluator.py", quiet=True)
        run(proof / "weyl_residue_audit.py", quiet=True)
        run(w / "verify.py", "--full")
        extra = ["--additional"] if args.full else []
        run(work / "audit/independent_width.py", *extra)
        if args.full:
            check_diagnostics(w)
            run(e / "verify_multiquadratic.py", "--full-quadratic", "--workers",
                args.workers, "--output", work / "fresh")
    print("Full regeneration passed." if args.full else "Saved end-parabolic audit and width-two checks passed.")


if __name__ == "__main__":
    main()
