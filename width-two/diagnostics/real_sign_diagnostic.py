"""Direct interval evaluation of the full width-two composition formula.

Research diagnostic. The formula is supplied by a separate Weyl-residue
derivation. No zero conclusion follows until that identity and the lack
of poles on the sign-change interval have been established.
"""

import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys
import time

from flint import arb, ctx


def lam(s):
    s=arb(s)
    if s < arb(1)/2:
        s=1-s
    return (s/2).gamma()*(-s*arb.pi().log()/2).exp()*s.zeta()


def build(maxj):
    """Normalized first-last composition matrices, plus B coefficients."""
    v=[arb(1) for _ in range(maxj+1)]
    for j in range(2,maxj+1):
        v[j]=v[j-1]*lam(j)
    rho=[[arb(0)]*(maxj+1) for _ in range(maxj+1)]
    for i in range(maxj+1):
        for j in range(maxj+1-i):
            rho[i][j]=v[i]*v[j]/v[i+j]
    T=[None]*(maxj+1)
    A=[None]*(maxj+1)
    for b in range(1,maxj+1):
        T[b]=[[arb(0) for _ in range(b+1)] for _ in range(b+1)]
        T[b][b][b]=arb(1)
        for d in range(1,b):
            size=b-d
            for e in range(d,size+1):
                if e==size:
                    total=arb(1)/(d+size)
                else:
                    total=sum((T[size][f][e]/(d+f) for f in range(1,size-e+1)),arb(0))
                value=-rho[d][size]*total
                T[b][d][e]=T[b][e][d]=value
        A[b]=[sum(T[b][d],arb(0)) for d in range(b+1)]
    return v,rho,T,A


def evaluate(n,x,rho,T,A):
    m=n-2
    x=arb(x)
    values={h:lam(x-h) for h in range(n)}
    denominator=values[0]*values[1]

    @lru_cache(None)
    def B(j,offset,sign=1):
        if not j:return arb(1)
        u=sign*x+offset
        return sum((A[j][d]/(u-d) for d in range(1,j+1)),arb(0))

    @lru_cache(None)
    def C(b,a):
        if not b:return -arb(1)/2
        U=x-a-2
        V=a+b-x
        total=1/((U-b)*(V-b))
        for d in range(1,b):
            for e in range(1,b-d+1):
                total+=T[b][d][e]/((U-d)*(V-e))
        return total

    ascending=arb(0)
    descending=arb(0)
    for a in range(m+1):
        c=m-a
        ascending += lam(2)*rho[a][c]*B(a,a,-1)*B(c,-a-2)*values[a+1]*values[a]/denominator
    for a in range(m+1):
        for b in range(m-a+1):
            c=m-a-b
            mass=rho[a][b+c]*rho[b][c]
            descending+=mass*B(a,a+1,-1)*C(b,a)*B(c,-a-b-1)*values[a+1]*values[a+b]/denominator
    endpoint=lam(2)*B(m,-2)-B(m,-1)/2
    return ascending+descending,endpoint,ascending,descending


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--ranks',type=int,nargs='+',default=[64])
    p.add_argument('--precision',type=int,default=384)
    p.add_argument('--output',type=Path,default=Path(__file__).with_name('real_sign_diagnostic.json'))
    args=p.parse_args()
    ctx.prec=args.precision
    start=time.monotonic()
    v,rho,T,A=build(max(args.ranks)-2)
    print('Matrices built',round(time.monotonic()-start,2),flush=True)
    out=[]
    for n in args.ranks:
        beta=arb(n)-lam(2)/(lam(2)-arb(1)/2)
        for offset in [arb(89)/4,arb(177)/8]:
            x=arb(n)-offset
            then=time.monotonic()
            value,endpoint,ascending,descending=evaluate(n,x,rho,T,A)
            row={'n':n,'x':str(x),'beta_main':beta.str(80,more=True),
                 'normalized_full_value':value.str(80,more=True),
                 'normalized_endpoint':endpoint.str(80,more=True),
                 'ascending':ascending.str(80,more=True),'descending':descending.str(80,more=True),
                 'sign':1 if value>0 else -1 if value<0 else 0,
                 'precision_bits':ctx.prec,'seconds':time.monotonic()-then}
            out.append(row);print(json.dumps(row),flush=True)
            args.output.write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':main()
