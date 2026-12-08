"""Rigorous finite quadratic-field comparison certificates.

The generic algebra and vertical-line error bound are imported unchanged
from the rational-field verifier.  Fast real L-values use a finite
Dirichlet sum with an explicit absolute tail.  Failed comparisons are
retried with native Arb L-values before being sent to the contour verifier.
"""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse
import json
import time

from flint import arb, acb, ctx
from weng_certify import Lambda_real, error, half_polys, big_radius, Xi
from quadratic_lfunction import QuadL, is_fundamental_discriminant

ctx.prec = 256


def bound_text(value):
    """Serialize a rigorous upper endpoint without display-driven widening.

    Arb's default string display can round a wide interval's midpoint to
    one even when its internally represented upper endpoint is below one.
    Report the upper endpoint itself to retain directly reviewable bounds.
    """
    result=value.upper().str(100,more=True)
    assert not value<1 or arb(result)<1
    return result


@lru_cache(None)
def inverse_powers(N=128, maxj=27):
    rows = [[arb(0)]*(N+1) for _ in range(maxj+1)]
    for k in range(1,N+1):
        inv=arb(1)/k
        v=inv
        for j in range(2,maxj+1):
            v*=inv
            rows[j][k]=v
    return rows


@lru_cache(None)
def q_factors(maxj=27):
    return [None,None]+[Lambda_real(j) for j in range(2,maxj+1)]


def integer_l_values(ql, maxj, fast):
    out=[None]*(maxj+1)
    out[1]=ql.L1
    if not fast:
        for j in range(2,maxj+1):
            out[j]=ql.chi.l_function(acb(j)).real
            assert out[j]>0
        return out
    N=128
    powers=inverse_powers(N,maxj)
    exponent=int(ql.chi.group().exponent())
    signs=[]
    for k in range(1,N+1):
        a=ql.chi.chi_exponent(k)
        if a is None: signs.append(0)
        elif int(a)==0: signs.append(1)
        else:
            assert 2*int(a)==exponent
            signs.append(-1)
    for j in range(2,maxj+1):
        s=sum((sgn*powers[j][k] for k,sgn in enumerate(signs,1) if sgn),arb(0))
        tail=arb(N)**(1-j)/(j-1)
        out[j]=s+arb(0,tail.upper())
        assert out[j]>0
    return out


def build_quad(ql, maxj=27, fast=False):
    values=integer_l_values(ql,maxj,fast)
    qq=q_factors(maxj)
    lam=[None,None]
    base=(arb(1+ql.a)/2).gamma()
    logq=(arb(ql.q)/arb.pi()).log()
    for j in range(2,maxj+1):
        factor=(logq*arb(j-1)/2).exp()*(arb(j+ql.a)/2).gamma()/base
        lam.append(qq[j]*factor*values[j]/ql.L1)
        assert lam[j]>0
    v=[arb(1)]*(maxj+1)
    a=[None]*(maxj+1)
    L=[None]*(maxj+1)
    for j in range(1,maxj+1):
        if j>1:v[j]=v[j-1]*lam[j]
        a[j]=[arb(0)]*(j+1)
        L[j]=[arb(0)]*(j+1)
        a[j][j]=v[j]
        L[j][j]=arb(1)
        for d in range(1,j):
            a[j][d]=-v[d]*sum((a[j-d][b]/(d+b) for b in range(1,j-d+1)),arb(0))
            L[j][d]=v[d]*v[j-d]/v[j]*sum((L[j-d][b]/(d+b) for b in range(1,j-d+1)),arb(0))
    return lam,v,a,L


def comparisons(lam,v,a,L):
    actual=[None]+[[abs(x)/v[j] for x in a[j]] for j in range(1,len(a))]
    out=[]
    for n in range(3,len(a)+1):
        if n==3:
            b=arb(3)/(2*lam[2])
            out.append({'rank':n,'method':'rank_three_line_one','bounds':[bound_text(b)],'passed':b<1})
            continue
        displacements=([None] if n%2 else [Fraction(1,4),Fraction(1,2),Fraction(3,4)])
        for delta in displacements:
            sigmas=([Fraction(n,2)] if delta is None else
                    [Fraction(n,2)-delta,Fraction(n,2)+delta])
            pos=[error(n,s,v,L) for s in sigmas]
            if all(z<1 for z in pos):
                vals,method=pos,'positive'
            else:
                vals=[error(n,s,v,actual) for s in sigmas]
                method='grouped'
            if all(z<1 for z in vals):break
        out.append({'rank':n,'method':method,'lines':[str(s) for s in sigmas],
                    'bounds':[bound_text(z) for z in vals],'passed':all(z<1 for z in vals)})
    return out


def certify_field(D):
    ctx.prec=256
    t=time.monotonic()
    ql=QuadL(D)
    data=build_quad(ql,27,fast=True)
    rows=comparisons(*data)
    method='dirichlet_series_128'
    if not all(r['passed'] for r in rows):
        data=build_quad(ql,27,fast=False)
        rows=comparisons(*data)
        method='native_arb'
    return {'discriminant':D,'conductor':abs(D),'conrey_label':int(ql.chi.number()),
            'precision_bits':ctx.prec,'l_value_method':method,
            'L1':str(ql.L1),'lambda2':str(data[0][2]),'ranks':rows,
            'contour_ranks':[r['rank'] for r in rows if not r['passed']],
            'seconds':time.monotonic()-t}


def discriminants(real_limit=4096,imaginary_limit=2048):
    values=[d for d in range(2,real_limit) if is_fundamental_discriminant(d)]
    values += [-d for d in range(3,imaginary_limit) if is_fundamental_discriminant(-d)]
    return sorted(values,key=lambda d:(abs(d),d))


def main():
    if not __debug__:raise RuntimeError('Run without -O; assertions are required.')
    parser=argparse.ArgumentParser()
    parser.add_argument('discriminants',type=int,nargs='*')
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--output',default='quadratic_comparisons.jsonl')
    parser.add_argument('--real-limit',type=int,default=4096)
    parser.add_argument('--imaginary-limit',type=int,default=2048)
    args=parser.parse_args()
    ds=args.discriminants or discriminants(args.real_limit,args.imaginary_limit)
    print('Fields to verify:',len(ds),flush=True)
    failed=[]
    with Path(args.output).open('w') as stream, ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,r in enumerate(pool.map(certify_field,ds),1):
            stream.write(json.dumps(r)+'\n');stream.flush()
            if r['contour_ranks']:
                failed.extend((r['discriminant'],n) for n in r['contour_ranks'])
                print('Contour cases:',r['discriminant'],r['contour_ranks'],flush=True)
            if i%100==0 or i==len(ds):print('Completed',i,'of',len(ds),flush=True)
    print('Required contour pairs:',failed,flush=True)


if __name__=='__main__':main()
