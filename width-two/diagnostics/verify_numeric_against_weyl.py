"""Compare numeric matrix evaluation with independent exact Weyl coefficients."""
from pathlib import Path
import json
import sympy as S
from flint import arb,ctx
from real_sign_diagnostic import build,evaluate,lam


def substitute(expr,values):
    if expr.is_Rational:return arb(int(expr.p))/int(expr.q)
    if expr.is_Symbol:return values[str(expr)]
    if expr.is_Add:return sum((substitute(a,values) for a in expr.args),arb(0))
    if expr.is_Mul:
        result=arb(1)
        for a in expr.args:result*=substitute(a,values)
        return result
    if expr.is_Pow:
        base,exponent=expr.args
        assert exponent.is_Integer
        return substitute(base,values)**int(exponent)
    raise ValueError(expr)


def main():
    ctx.prec=384
    root=Path(__file__).parent
    v,rho,T,A=build(6)
    results=[]
    for n in range(4,9):
        coefficients=json.loads((root/f'weyl_coefficients_n{n}.json').read_text())
        for x in [arb(n)/2+arb(3)/8,arb(n)-arb(3)/8]:
            assignments={'x':x,**{f'L{j}':lam(j) for j in range(2,n-1)}}
            direct=arb(0)
            for shifts,coefficient in coefficients.items():
                a,b=map(int,shifts.split(','))
                direct+=substitute(S.sympify(coefficient),assignments)*lam(x-a)*lam(x-b)
            direct/=v[n-2]*lam(x)*lam(x-1)
            computed=evaluate(n,x,rho,T,A)[0]
            assert computed.is_finite() and direct.is_finite()
            assert (computed-direct).contains(0),(n,x,direct,computed)
            results.append({'n':n,'x':str(x),'agreement':True,'direct':direct.str(60,more=True),'matrix':computed.str(60,more=True)})
    (root/'numeric_weyl_checks.json').write_text(json.dumps(results,indent=2)+'\n')
    print('All',len(results),'numeric/direct-Weyl formula checks passed.')


if __name__=='__main__':main()
