"""Independent exact-arithmetic coverage and serialized-certificate audit.

This checks every required comparison/contour record and its stored
enclosure implications. It does not rerun Arb special functions or the
adaptive contour algorithm. Use the reproduction programs for that step.
Only Python's standard library is required.
"""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from math import gcd, prod
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def enclosure(text):
    """Return exact rational endpoints of a finite decimal Arb display."""
    if not isinstance(text, str):
        raise AssertionError("Enclosure must be serialized text")
    match = re.fullmatch(r"\[(.*) \+/- (.*)\]", text)
    if match:
        midpoint, radius = Fraction(match[1]), Fraction(match[2])
        assert radius >= 0
        return midpoint - radius, midpoint + radius
    value = Fraction(text)
    return value, value


def squarefree(n):
    assert n >= 1
    p = 2
    while p * p <= n:
        if n % (p * p) == 0:
            return False
        p += 1
    return True


def radicand(D):
    assert isinstance(D, int) and D not in (0, 1)
    if D % 4 == 1:
        d = D
    else:
        assert D % 4 == 0 and (D // 4) % 4 in (2, 3)
        d = D // 4
    assert squarefree(abs(d))
    return d


def multiply(a, b):
    return a * b // gcd(abs(a), abs(b)) ** 2


def metadata(ds):
    assert ds == sorted(ds) and len(set(ds)) == len(ds)
    classes = {1} | {radicand(D) for D in ds}
    degree = len(ds) + 1
    assert degree in (1, 4, 8) and len(classes) == degree
    assert all(multiply(a, b) in classes for a in classes for b in classes)
    odd = sum(D < 0 for D in ds)
    assert odd in (0, degree // 2)
    return degree, [degree - 2 * odd, odd], prod(abs(D) for D in ds), classes


def check_record_metadata(record, expected):
    ds = expected["quadratic_discriminants"]
    degree, signature, discriminant, classes = metadata(ds)
    assert record["field_id"] == expected["field_id"]
    assert record["quadratic_discriminants"] == ds
    assert record["degree"] == degree
    assert record["signature"] == signature
    assert record["absolute_discriminant"] == discriminant
    if "squareclass_basis" in record:
        generated = {1}
        for a in record["squareclass_basis"]:
            assert a in classes and a not in generated
            generated |= {multiply(a, b) for b in generated}
        assert generated == classes
        assert 2 ** len(record["squareclass_basis"]) == degree
        assert record["squareclass_dimension"] == len(record["squareclass_basis"])


def conrey_label(D):
    q = abs(D)
    if q % 8:
        return q - 1
    t = q // 8
    assert t % 2 == 1
    local_parity = int(D < 0) ^ int(t % 4 == 3)
    label8 = 3 if local_parity else 5
    return label8 if t == 1 else label8 + 8 * (((-1 - label8) * pow(8, -1, t)) % t)


def load_jsonl(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def check_lines(row):
    n = row["rank"]
    bounds = row["bounds"]
    if n == 3:
        assert row["method"] == "rank_three_line_one"
        assert len(bounds) == 1
        return
    assert row["method"] in ("positive", "grouped")
    lines = list(map(Fraction, row["lines"]))
    assert len(bounds) == len(lines)
    c = Fraction(n, 2)
    if n % 2:
        assert lines == [c]
    else:
        assert len(lines) == 2 and lines[0] < c < lines[1]
        assert c - lines[0] == lines[1] - c
        assert c - lines[0] in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4))


def audit(candidate_file, comparison_dir, contour_dir):
    candidates = json.loads(candidate_file.read_text())
    expected = {"mq1_Q": {"field_id": "mq1_Q", "quadratic_discriminants": []}}
    for dimension, count in ((2, 266), (3, 40)):
        rows = sorted(tuple(sorted(row)) for row in candidates[str(dimension)])
        assert len(rows) == count and len(set(rows)) == count
        for index, ds in enumerate(rows, 1):
            field_id = f"mq{2**dimension}_{index:03d}"
            expected[field_id] = {"field_id": field_id, "quadratic_discriminants": list(ds)}
            assert metadata(list(ds))[0] == 2**dimension
    assert len(expected) == 307

    candidate_hash = hashlib.sha256(candidate_file.read_bytes()).hexdigest()
    for directory, expected_ids in (
        (comparison_dir, set(expected) - {"mq1_Q"}),
        (comparison_dir / "rational_base", {"mq1_Q"}),
    ):
        manifest = json.loads((directory / "field_manifest.json").read_text())
        assert manifest["candidate_file_sha256"] == candidate_hash
        assert manifest["precision_bits"] >= 256
        manifest_ids = [field["field_id"] for field in manifest["fields"]]
        assert set(manifest_ids) == expected_ids and len(manifest_ids) == len(expected_ids)
        for field in manifest["fields"]:
            check_record_metadata(field, expected[field["field_id"]])
        for name, wanted in manifest["source_hashes"].items():
            assert hashlib.sha256((ROOT / "prior_proof/quadratic_weng_all_rank" / name).read_bytes()).hexdigest() == wanted

    records = load_jsonl(comparison_dir / "comparisons.jsonl")
    records += load_jsonl(comparison_dir / "rational_base" / "comparisons.jsonl")
    assert len(records) == 307
    seen_fields, rows_by_key = set(), {}
    comparison_counts = Counter()
    strict_endpoint_checks = 0
    failed = set()
    max_pass_upper = Fraction(0)
    for record in records:
        field_id = record["field_id"]
        assert field_id in expected and field_id not in seen_fields
        seen_fields.add(field_id)
        check_record_metadata(record, expected[field_id])
        assert record["precision_bits"] >= 256
        assert record["l_value_method"] == "native_arb"
        assert record["normalization_check"] == "quadratic_blocks_and_direct_signature_formulas_overlap"
        assert record["character_conrey_labels"] == list(map(conrey_label, record["quadratic_discriminants"]))
        assert set(record["lambda_integer_values"]) == {str(j) for j in range(2, 28)}
        for value in record["lambda_integer_values"].values():
            assert enclosure(value)[0] > 0
        assert sorted(row["rank"] for row in record["ranks"]) == list(range(3, 29))
        failure_ranks = []
        for row in record["ranks"]:
            key = (field_id, row["rank"])
            assert key not in rows_by_key
            rows_by_key[key] = row
            assert isinstance(row["passed"], bool)
            check_lines(row)
            upper_bounds = [enclosure(text)[1] for text in row["bounds"]]
            if row["passed"]:
                assert all(bound < 1 for bound in upper_bounds), key
                assert enclosure(row["positive_leading_coefficient"])[0] > 0, key
                strict_endpoint_checks += len(upper_bounds)
                max_pass_upper = max(max_pass_upper, *upper_bounds)
                comparison_counts[row["method"]] += 1
            else:
                failed.add(key)
                failure_ranks.append(row["rank"])
        assert record["unresolved_ranks"] == failure_ranks
    assert seen_fields == set(expected)
    assert len(rows_by_key) == 307 * 26 == 7982
    assert len(failed) == 40
    assert sum(field_id == "mq1_Q" for field_id, _ in failed) == 17

    for directory, relevant in (
        (comparison_dir, {key for key in failed if key[0] != "mq1_Q"}),
        (comparison_dir / "rational_base", {key for key in failed if key[0] == "mq1_Q"}),
    ):
        tasks = json.loads((directory / "unresolved.json").read_text())
        listed = set()
        for task in tasks:
            check_record_metadata(task, expected[task["field_id"]])
            assert len(set(task["ranks"])) == len(task["ranks"])
            for n in task["ranks"]:
                key = (task["field_id"], n)
                assert key not in listed
                listed.add(key)
        assert listed == relevant

    contour_records = load_jsonl(contour_dir / "multiquadratic_contours.jsonl")
    contour_records += load_jsonl(contour_dir / "rational_contours.jsonl")
    contour_keys = set()
    boxes = Counter()
    max_radius = max_depth = 0
    for record in contour_records:
        field_id, n = record["field_id"], record["rank"]
        key = (field_id, n)
        assert key in failed and key not in contour_keys, key
        contour_keys.add(key)
        check_record_metadata(record, expected[field_id])
        assert record["precision_bits"] >= 256
        assert record["half_contour"] is True
        radius = record["radius"]
        assert isinstance(radius, int) and radius >= 1 and radius & (radius-1) == 0
        assert record["winding"] == (n-1)//2
        low, high = enclosure(record["winding_interval"])
        ceiling_low = -((-low.numerator)//low.denominator)
        floor_high = high.numerator//high.denominator
        assert ceiling_low == floor_high == record["winding"], (key, low, high)
        assert enclosure(record["leading_coefficient"])[0] > 0
        assert isinstance(record["accepted"], int) and record["accepted"] >= 3
        assert isinstance(record["boxes"], int) and record["boxes"] >= record["accepted"]
        assert 0 <= record["max_depth"] <= 70
        group = "Q" if field_id == "mq1_Q" else "multiquadratic"
        boxes[group] += record["accepted"]
        max_radius = max(max_radius, radius)
        max_depth = max(max_depth, record["max_depth"])
    assert contour_keys == failed, sorted(failed - contour_keys)
    assert len(contour_records) == 40
    assert comparison_counts == Counter({"positive": 7627, "rank_three_line_one": 297, "grouped": 18})
    return {
        "status": "passed",
        "scope": "serialized enclosures, exact metadata, and complete coverage; no numerical rerun",
        "candidate_fields": 306,
        "rational_base_fields": 1,
        "field_rank_pairs": len(rows_by_key),
        "comparison_certificates": sum(comparison_counts.values()),
        "comparison_methods": dict(comparison_counts),
        "strict_comparison_endpoint_checks": strict_endpoint_checks,
        "largest_recorded_comparison_upper_endpoint": str(max_pass_upper),
        "multiquadratic_contour_certificates": 23,
        "rational_contour_certificates": 17,
        "accepted_contour_boxes": dict(boxes),
        "maximum_recorded_radius": max_radius,
        "maximum_recorded_subdivision_depth": max_depth,
        "missing_pairs": 0,
        "duplicate_keys": 0,
        "input_sha256": {
            (str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in [candidate_file, comparison_dir / "comparisons.jsonl",
                         comparison_dir / "rational_base" / "comparisons.jsonl",
                         contour_dir / "multiquadratic_contours.jsonl",
                         contour_dir / "rational_contours.jsonl"]
        },
    }


def main():
    if not __debug__:
        raise RuntimeError("Run without -O; assertions are required.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path,
                        default=ROOT / "multiquadratic_reduction/candidate_spaces.json")
    parser.add_argument("--comparisons", type=Path, default=HERE)
    parser.add_argument("--contours", type=Path, default=HERE.parent / "contours")
    parser.add_argument("--output", type=Path, default=HERE / "independent_coverage.json")
    args = parser.parse_args()
    result = audit(args.candidates, args.comparisons, args.contours)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
