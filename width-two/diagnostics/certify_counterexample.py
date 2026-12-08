"""A strict real sign-change certificate for the full width-two expression.

The accompanying algebraic derivation identifies this expression with the
minimally completed T=0 Weyl period. This verifier establishes its signs;
the proof that its only possible poles are at integers establishes the
continuous interpolation needed by the intermediate value theorem.
"""

from fractions import Fraction
import argparse
import hashlib
import json
from pathlib import Path
import platform
import flint
from flint import arb,ctx
from real_sign_diagnostic import build,evaluate,lam


def run(precision=384,output=None):
    if not __debug__:raise RuntimeError('Assertions must remain enabled')
    ctx.prec=precision
    n=64
    m=n-2
    lower=Fraction(167,4)
    upper=Fraction(335,8)
    assert Fraction(n,2)<lower<upper
    assert lower.numerator//lower.denominator==upper.numerator//upper.denominator
    assert lower.denominator>1 and upper.denominator>1
    v,rho,T,A=build(m)
    records=[]
    for x,sign in [(lower,-1),(upper,1)]:
        xx=arb(x.numerator)/x.denominator
        value,endpoint,ascending,descending=evaluate(n,xx,rho,T,A)
        assert value.is_finite()
        assert value<0 if sign<0 else value>0
        bounds=(Fraction(-3118,10**9),Fraction(-3117,10**9)) if sign<0 else (Fraction(3157,10**9),Fraction(3158,10**9))
        assert value>arb(bounds[0].numerator)/bounds[0].denominator
        assert value<arb(bounds[1].numerator)/bounds[1].denominator
        normalizer=v[m]*lam(xx-1)*lam(xx)
        assert normalizer>0
        records.append({'x':str(x),'normalized_zeta':value.str(100,more=True),
                        'strict_sign':sign,'positive_normalizer':True,
                        'simple_rational_enclosure':list(map(str,bounds)),
                        'endpoint_part':endpoint.str(100,more=True),
                        'ascending_part':ascending.str(100,more=True),
                        'descending_part':descending.str(100,more=True)})
    root=Path(__file__).parent
    result={'n':n,'parabolic':[62,2],'normalization':'x=s_KKS+n; divide by v_(n-2) Lambda(x-1) Lambda(x)',
            'precision_bits':ctx.prec,'critical_line':str(Fraction(n,2)),
            'dependencies':{'python':platform.python_version(),'python_flint':flint.__version__,'FLINT':flint.__FLINT_VERSION__},
            'zero_interval':[str(lower),str(upper)],
            'reflected_zero_interval':[str(n-upper),str(n-lower)],
            'interval_contains_no_integer':True,'records':records,
            'source_sha256':{name:hashlib.sha256((root/name).read_bytes()).hexdigest()
                             for name in ['real_sign_diagnostic.py','certify_counterexample.py','weyl_width_two.py']}}
    (output or root/'counterexample_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--precision',type=int,default=384)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    run(args.precision,args.output)
