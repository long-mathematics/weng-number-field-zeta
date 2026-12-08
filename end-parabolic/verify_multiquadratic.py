#!/usr/bin/env python3
"""Audit or reproduce the all-rank multiquadratic Weng certificates.

--audit-saved checks stored intervals, exact metadata, enumeration and coverage.
The default regenerates the new comparison/contour certificates and inherited
infinite-tail inputs. Add --full-quadratic to regenerate the prior 1,873-field
calculation as well. The analytic implications are proved in the manuscript.
"""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PRIOR = ROOT/'prior_proof/quadratic_weng_all_rank'
NEW = ROOT/'multiquadratic_proof'


def run(script, arguments, log):
    log.parent.mkdir(parents=True, exist_ok=True)
    print('Running', script.name, flush=True)
    with log.open('w') as stream:
        subprocess.run([sys.executable, str(script), *map(str, arguments)],
                       cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, check=True)


def check_hashes():
    manifest = ROOT/'SHA256SUMS'
    for line in manifest.read_text().splitlines():
        digest, name = line.split('  ', 1)
        p = ROOT/name
        if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            raise RuntimeError('Digest mismatch: '+name)


def combined_summary(extension, output, quadratic):
    old = json.loads(quadratic.read_text())
    assert old['all_cases_covered'] is True
    result = {
        'status': 'all required finite cases covered',
        'scope': 'Zero-truncation SL_n/P_(n-1,1) Weyl-period zeta; all multiquadratic K/Q, including Q; n>=2',
        'quadratic_fields': old['fields'],
        'new_multiquadratic_fields': extension['candidate_fields'],
        'rational_base_fields': extension['rational_base_fields'],
        'finite_fields_total': old['fields']+extension['candidate_fields']+extension['rational_base_fields'],
        'finite_field_rank_pairs': old['field_rank_cases']+extension['field_rank_pairs'],
        'comparison_certificates': old['comparison_cases']+extension['comparison_certificates'],
        'contour_certificates': old['contour_cases']+extension['multiquadratic_contour_certificates']+extension['rational_contour_certificates'],
        'accepted_continuous_upper_boundary_segments': old['total_accepted_half_boundary_segments']+sum(extension['accepted_contour_boxes'].values()),
        'new_coverage': extension,
        'infinite_ranges': {
            'rank_two': 'Analytic shifted-factor comparison over every number field',
            'ranks_at_least_29': 'Galois inheritance from rational positive comparisons and the analytic rank tail',
            'large_quadratic_discriminants': 'Real D>=4096 and imaginary |D|>=2048 positive envelopes',
            'multiquadratic_degrees_at_least_16': 'Relative positive inheritance and exhaustive 138/266/40/0 squareclass enumeration',
        },
        'external_refereeing_or_formal_verification': False,
    }
    assert (result['finite_fields_total'],result['finite_field_rank_pairs'],
            result['comparison_certificates'],result['contour_certificates']) == (2180,56680,56400,280)
    output.write_text(json.dumps(result, indent=2)+'\n')
    return result


def main():
    if not __debug__:
        raise RuntimeError('Run without Python -O; assertions are part of the verification.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit-saved', action='store_true')
    parser.add_argument('--full-quadratic', action='store_true')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--output', type=Path, default=ROOT/'reproduced')
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be positive')
    if args.audit_saved and args.full_quadratic:
        parser.error('--full-quadratic cannot be combined with --audit-saved')
    check_hashes()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    run(PRIOR/'verify_quadratic.py', ['--audit-saved'], out/'quadratic_saved_audit.txt')
    run(ROOT/'multiquadratic_reduction/enumerate_candidates.py',
        ['--records', PRIOR/'verification/quadratic_comparisons_verified.jsonl',
         '--output', out/'reduction'],
        out/'squareclass_reduction.txt')
    assert (out/'reduction/candidate_spaces.json').read_bytes() == (ROOT/'multiquadratic_reduction/candidate_spaces.json').read_bytes()
    run(NEW/'independent_reduction_audit.py', [], out/'independent_reduction.txt')

    if args.audit_saved:
        comparisons = NEW/'comparisons'
        contours = NEW/'contours'
    else:
        comparisons, contours = out/'comparisons', out/'contours'
        comparisons.mkdir(exist_ok=True)
        contours.mkdir(exist_ok=True)
        run(PRIOR/'weng_tail_rational_certificate.py', [], out/'rational_tail.txt')
        sys.path.insert(0, str(PRIOR))
        from verify_quadratic import rational_comparisons
        from quadratic_discriminant_tail import certify
        (out/'rational_comparisons.json').write_text(json.dumps(rational_comparisons(),indent=2)+'\n')
        (out/'quadratic_discriminant_tails.json').write_text(json.dumps([certify(4096,0),certify(2048,1)],indent=2)+'\n')
        run(NEW/'comparisons/multiquadratic_compare.py',
            ['--output-dir',comparisons], out/'multiquadratic_comparison_progress.txt')
        run(NEW/'comparisons/multiquadratic_compare.py',
            ['--q-only','--output-dir',comparisons/'rational_base'], out/'rational_comparison_progress.txt')
        run(NEW/'contours/multiquadratic_contour.py',
            ['--comparisons',comparisons/'comparisons.jsonl',
             '--output',contours/'multiquadratic_contours.jsonl','--workers',args.workers],
            out/'multiquadratic_contour_progress.txt')
        run(NEW/'contours/multiquadratic_contour.py',
            ['--comparisons',comparisons/'rational_base/comparisons.jsonl',
             '--output',contours/'rational_contours.jsonl','--workers',args.workers],
            out/'rational_contour_progress.txt')
        if args.full_quadratic:
            run(PRIOR/'verify_quadratic.py',
                ['--workers',args.workers,'--output',out/'quadratic_reproduced'],
                out/'quadratic_full_progress.txt')

    run(NEW/'comparisons/audit_multiquadratic.py',
        ['--comparisons',comparisons,'--contours',contours,
         '--output',out/'extension_coverage.json'],out/'extension_coverage.txt')
    extension = json.loads((out/'extension_coverage.json').read_text())
    quadratic = PRIOR/'verification/coverage.json'
    if args.full_quadratic:
        quadratic = out/'quadratic_reproduced/coverage.json'
        run(ROOT/'multiquadratic_reduction/enumerate_candidates.py',
            ['--records', out/'quadratic_reproduced/fields.jsonl', '--output', out/'fresh_reduction'],
            out/'fresh_reduction.txt')
        assert (out/'fresh_reduction/candidate_spaces.json').read_bytes() == (ROOT/'multiquadratic_reduction/candidate_spaces.json').read_bytes()
    result = combined_summary(extension,out/'combined_coverage.json',quadratic)
    print(json.dumps({k:v for k,v in result.items() if k not in ('new_coverage','infinite_ranges')},indent=2))
    print('Saved-enclosure audit passed.' if args.audit_saved else 'Regenerated certificates and coverage passed.')


if __name__ == '__main__':
    main()
