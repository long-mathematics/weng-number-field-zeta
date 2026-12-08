"""Reproduce and check every certificate for the quadratic Weng theorem."""
from pathlib import Path
from fractions import Fraction
import argparse,json,subprocess,sys
from flint import arb,ctx


def rational_comparisons():
    from weng_certify import build,error
    ctx.prec=256
    v,a,L=build(128)
    rows=[]
    for n in range(29,128):
        lines=([Fraction(n,2)] if n%2 else
               [Fraction(n,2)-Fraction(1,4),Fraction(n,2)+Fraction(1,4)])
        bounds=[error(n,s,v,L) for s in lines]
        assert all(b<arb(403)/1000 for b in bounds),(n,bounds)
        rows.append({'rank':n,'lines':[str(s) for s in lines],
                     'bounds':[str(b) for b in bounds],'precision_bits':ctx.prec})
    return rows


def coverage(comparisons,contours):
    from quadratic_certify import discriminants
    ctx.prec=256
    assert len(comparisons)==len(discriminants())==1873
    assert sorted(r['discriminant'] for r in comparisons)==sorted(discriminants())
    needed=set()
    passed=0
    for row in comparisons:
        assert [r['rank'] for r in row['ranks']]==list(range(3,29))
        for result in row['ranks']:
            n = result['rank']
            assert len(result['bounds']) == (1 if n % 2 else 2)
            if n == 3:
                assert result['method'] == 'rank_three_line_one'
            else:
                assert result['method'] in ('positive', 'grouped')
                lines = [Fraction(s) for s in result['lines']]
                c = Fraction(n, 2)
                if n % 2:
                    assert lines == [c]
                else:
                    delta = c - lines[0]
                    assert delta in (Fraction(1,4), Fraction(1,2), Fraction(3,4))
                    assert lines == [c-delta, c+delta]
            assert result['passed']==all(arb(b)<1 for b in result['bounds'])
        fail=[r['rank'] for r in row['ranks'] if not r['passed']]
        assert row['contour_ranks']==fail
        needed.update((row['discriminant'],n) for n in fail)
        passed+=26-len(fail)
    got=[(r['discriminant'],r['rank']) for r in contours]
    assert len(got)==len(set(got))
    assert set(got)==needed,('coverage mismatch',needed-set(got),set(got)-needed)
    for row in contours:
        assert row['half_contour'] is True and row['precision_bits'] == 256
        assert row['accepted'] >= 3 and row['boxes'] == 2*row['accepted']-3
        assert 0 <= row['max_depth'] <= 70
        assert row['winding']==(row['rank']-1)//2
        integer=arb(row['winding_interval']).unique_fmpz()
        assert integer is not None and int(integer)==row['winding']
        assert arb(row['leading_coefficient'])>0
        assert row['radius']>0 and row['radius']&(row['radius']-1)==0
    return {'fields':len(comparisons),'real_fields':sum(r['discriminant']>0 for r in comparisons),
            'imaginary_fields':sum(r['discriminant']<0 for r in comparisons),
            'rank_min':3,'rank_max':28,'field_rank_cases':26*len(comparisons),
            'comparison_cases':passed,'contour_cases':len(contours),
            'contour_fields':len({r['discriminant'] for r in contours}),
            'maximum_contour_abs_discriminant':max(abs(r['discriminant']) for r in contours),
            'contours_by_rank':{str(n):sum(r['rank']==n for r in contours) for n in range(3,29)},
            'total_accepted_half_boundary_segments':sum(r['accepted'] for r in contours),
            'all_cases_covered':True}


def main():
    if not __debug__:raise RuntimeError('Run without -O; assertions are required.')
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--output',default='reproduced')
    parser.add_argument('--audit-saved',action='store_true',
        help='Check supplied enclosures and exact coverage without regenerating contours.')
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    if args.audit_saved:
        ctx.prec=256
        saved=root/'verification'
        rational=json.loads((saved/'rational_comparisons.json').read_text())
        assert [r['rank'] for r in rational]==list(range(29,128))
        assert all(arb(b)<arb(403)/1000 for r in rational for b in r['bounds'])
        envelope=json.loads((saved/'discriminant_tail.json').read_text())
        assert [(r['minimum_discriminant'],r['parity']) for r in envelope]==[(4096,0),(2048,1)]
        for field in envelope:
            assert [r['rank'] for r in field['ranks']]==list(range(3,29))
            assert all(r['pass'] and all(arb(b)<1 for b in r['bounds']) for r in field['ranks'])
        fields=[json.loads(s) for s in (saved/'quadratic_comparisons_verified.jsonl').read_text().splitlines()]
        contours=[json.loads(s) for s in (saved/'quadratic_contours_verified.jsonl').read_text().splitlines()]
        pairs = json.loads((saved/'quadratic_contour_pairs_refined.json').read_text())
        assert pairs == [[f['discriminant'], n] for f in fields for n in f['contour_ranks']]
        summary=coverage(fields,contours)
        assert summary==json.loads((saved/'coverage.json').read_text())
        print(json.dumps(summary,indent=2))
        print('Saved enclosures and coverage passed. This audit does not regenerate the computations.')
        return
    out=(root/args.output).resolve();out.mkdir(exist_ok=True,parents=True)
    def run(name,arguments,log):
        print('Running',name,flush=True)
        with (out/log).open('w') as stream:
            subprocess.run([sys.executable,str(root/name),*arguments],cwd=root,stdout=stream,check=True)
    run('weng_tail_rational_certificate.py',[],'rational_tail.txt')
    (out/'rational_comparisons.json').write_text(json.dumps(rational_comparisons(),indent=2)+'\n')
    run('quadratic_discriminant_tail.py',[],'discriminant_tail.json')
    run('quadratic_certify.py',['--workers',str(args.workers),'--output',str(out/'fields.jsonl')],'field_progress.txt')
    fields=[json.loads(s) for s in (out/'fields.jsonl').read_text().splitlines()]
    pairs=[(r['discriminant'],n) for r in fields for n in r['contour_ranks']]
    (out/'contour_pairs.json').write_text(json.dumps(pairs)+'\n')
    run('quadratic_contour_certificate.py',['--workers',str(args.workers),
        '--input',str(out/'contour_pairs.json'),'--output',str(out/'contours.jsonl')],'contour_progress.txt')
    contours=[json.loads(s) for s in (out/'contours.jsonl').read_text().splitlines()]
    summary=coverage(fields,contours)
    (out/'coverage.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
    print('All finite certificates passed. The manuscript proves the infinite rank and discriminant tails.',flush=True)


if __name__=='__main__':main()
