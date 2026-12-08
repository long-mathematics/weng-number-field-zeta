"""Exact coverage, endpoint, and provenance audit of contour output records.

This verifier checks the saved intervals and their coverage independently
of Arb. To recompute every continuous image enclosure, replay the contour
program itself using the recorded commands.
"""

from fractions import Fraction
import hashlib
import json
from pathlib import Path
import platform
import re


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BALL = re.compile(r"^\[([^\[\]]+?)\s*\+/-\s*([^\[\]]+)\]$")


def interval(text):
    match = BALL.fullmatch(text.strip())
    if match:
        center, radius = map(Fraction, match.groups())
        assert radius >= 0
        return center-radius, center+radius
    point = Fraction(text)
    return point, point


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_branch(comparisons, output, expected_count):
    expected = {}
    for line in comparisons.read_text().splitlines():
        record = json.loads(line)
        for row in record["ranks"]:
            if not row["passed"]:
                key = tuple(record["quadratic_discriminants"]), row["rank"]
                assert key not in expected
                expected[key] = record["field_id"]
    records = [json.loads(line) for line in output.read_text().splitlines()]
    actual = {}
    for row in records:
        key = tuple(row["quadratic_discriminants"]), row["rank"]
        assert key not in actual
        actual[key] = row["field_id"]
        wanted = (row["rank"]-1)//2
        lo, hi = interval(row["winding_interval"])
        assert wanted-1 < lo <= wanted <= hi < wanted+1
        assert row["winding"] == wanted
        assert interval(row["leading_coefficient"])[0] > 0
        radius = row["radius"]
        assert radius >= 1 and radius & (radius-1) == 0
        assert row["precision_bits"] == 256
        assert row["boxes"] == 2*row["accepted"]-3
        assert 0 <= row["max_depth"] <= 70
        assert row["half_contour"] is True
    assert actual == expected
    assert len(records) == expected_count
    return {
        "cases": len(records),
        "accepted_continuous_upper_segments": sum(row["accepted"] for row in records),
        "evaluated_boxes": sum(row["boxes"] for row in records),
        "maximum_depth": max(row["max_depth"] for row in records),
        "maximum_radius": max(row["radius"] for row in records),
        "comparison_input_sha256": digest(comparisons),
        "output_sha256": digest(output),
        "every_expected_case_present_once": True,
        "every_stored_winding_interval_has_correct_unique_integer": True,
        "every_leading_coefficient_strictly_positive": True,
    }


def main():
    if not __debug__:
        raise RuntimeError("Assertions must remain enabled")
    comparisons = ROOT / "multiquadratic_proof" / "comparisons"
    result = {
        "status": "All requested residual contour cases certified; analytical implications rely on the accompanying general half-sum lemmas.",
        "python_version": platform.python_version(),
        "arithmetic_library": "python-flint 0.9.0 (FLINT/Arb)",
        "multiquadratic": verify_branch(comparisons/"comparisons.jsonl", HERE/"multiquadratic_contours.jsonl", 23),
        "rational_base": verify_branch(comparisons/"rational_base"/"comparisons.jsonl", HERE/"rational_contours.jsonl", 17),
        "replay_commands_from_workspace_root": [
            "python multiquadratic_proof/contours/multiquadratic_contour.py --comparisons multiquadratic_proof/comparisons/comparisons.jsonl --output /path/to/new-multiquadratic-contours.jsonl --workers 4",
            "python multiquadratic_proof/contours/multiquadratic_contour.py --comparisons multiquadratic_proof/comparisons/rational_base/comparisons.jsonl --output /path/to/new-rational-contours.jsonl --workers 4",
        ],
    }
    dependencies = [HERE/"multiquadratic_contour.py", HERE/"verify_evaluator.py", Path(__file__), comparisons/"multiquadratic_compare.py"]
    for folder in [ROOT/"prior_proof"/"quadratic_weng_all_rank"]:
        for name in ["quadratic_lfunction.py", "weng_certify.py", "quadratic_certify.py"]:
            dependencies.append(folder/name)
    result["source_sha256"] = {str(path.relative_to(ROOT)):digest(path) for path in dependencies}
    (HERE/"contour_manifest.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
