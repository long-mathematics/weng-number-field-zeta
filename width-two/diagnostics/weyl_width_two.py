"""Independent exact Weyl enumeration for type-A width-two periods.

All lambda(2),...,lambda(n-2) are independent formal symbols. This code
constructs surviving Weyl summands directly, then compares them with a
separate composition implementation. It does not import the diagnostic
numeric evaluator or an all-rank formula module.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
import argparse
import json
from pathlib import Path
import time

import sympy as S


def audit(n, output_directory):
    started=time.monotonic()
    x=S.Symbol('x')
    m=n-2
    L={1:S.Integer(1),**{j:S.Symbol(f'L{j}') for j in range(2,m+1)}}
    v=[S.Integer(1)]*(m+1)
    for j in range(2,m+1):v[j]=v[j-1]*L[j]
    direct=defaultdict(lambda:S.Integer(0))
    surviving=0
    for tup in permutations(range(1,n+1)):
        w=(None,)+tup
        if any(not (w[i]>w[i+1] or w[i+1]==w[i]+1) for i in list(range(1,m))+[n-1]):
            continue
        surviving+=1
        inverse={w[i]:i for i in range(1,n+1)}
        constant=v[m]*L[2]
        variable=Counter({0:1,1:1})
        for i in range(1,n):
            for j in range(i+1,n+1):
                if w[i]>w[j]:
                    if (i<=m)==(j<=m):
                        h=j-i
                        constant*=L[h]/L[h+1]
                    else:
                        shift=n-j+i
                        variable[shift]+=1
                        variable[shift-1]-=1
        factors=[]
        for r in range(1,n):
            u,z=inverse[r],inverse[r+1]
            if (u<=m)==(z<=m):
                if z==u+1:continue
                denominator=S.Integer(z-u-1)
            elif u<=m:
                denominator=x-n+z-u-1
            else:
                denominator=-x+n+z-u-1
            constant/=denominator
        assert all(exponent>=0 for exponent in variable.values())
        for shift,exponent in variable.items():factors.extend([shift]*exponent)
        assert len(factors)==2
        direct[tuple(sorted(factors))]+=constant
    direct={key:S.cancel(value) for key,value in direct.items()}

    # Separate composition recurrence, including the two endpoint indices.
    T=[None]*(m+1)
    A=[None]*(m+1)
    for b in range(1,m+1):
        T[b]=[[S.Integer(0)]*(b+1) for _ in range(b+1)]
        T[b][b][b]=v[b]
        for d in range(1,b):
            for e in range(1,b-d+1):
                T[b][d][e]=-v[d]*sum(T[b-d][f][e]/(d+f) for f in range(1,b-d+1))
        for d in range(1,b+1):
            for e in range(1,b+1):assert S.expand(T[b][d][e]-T[b][e][d])==0
        A[b]=[sum(T[b][d]) for d in range(b+1)]
    def B(j,u):
        return S.Integer(1) if j==0 else sum(A[j][d]/(u-d) for d in range(1,j+1))
    def C(b,U,V):
        return -S.Rational(1,2) if b==0 else sum(T[b][d][e]/((U-d)*(V-e)) for d in range(1,b+1) for e in range(1,b+1))
    predicted=defaultdict(lambda:S.Integer(0))
    for a in range(m+1):
        c=m-a
        predicted[(a,a+1)]+=L[2]*B(a,a-x)*B(c,x-a-2)
    for a in range(m+1):
        for b in range(m-a+1):
            c=m-a-b
            key=tuple(sorted((a+1,a+b)))
            predicted[key]+=B(a,a+1-x)*C(b,x-a-2,a+b-x)*B(c,x-a-b-1)
    predicted={key:S.cancel(value) for key,value in predicted.items()}
    assert direct.keys()==predicted.keys(),(n,direct.keys(),predicted.keys())
    for key in direct:
        assert S.cancel(direct[key]-predicted[key])==0,(n,key,direct[key],predicted[key])
        reflected=tuple(sorted(n-1-h for h in key))
        assert S.cancel(direct[key]-direct[reflected].subs(x,n-x))==0,(n,key,'reflection')
    source={','.join(map(str,key)):str(S.factor(value)) for key,value in sorted(direct.items())}
    output_directory.mkdir(parents=True,exist_ok=True)
    (output_directory/f'weyl_coefficients_n{n}.json').write_text(json.dumps(source,indent=2)+'\n')
    return {'n':n,'surviving_weyl_terms':surviving,'completed_factor_monomials':len(direct),
            'formal_composition_identity':True,'functional_equation_identity':True,
            'seconds':time.monotonic()-started}


def main():
    if not __debug__:raise RuntimeError('Assertions must remain enabled')
    p=argparse.ArgumentParser()
    p.add_argument('--ranks',type=int,nargs='+',default=[4,5,6,7,8])
    p.add_argument('--output',type=Path,default=Path(__file__).parent)
    args=p.parse_args()
    results=[]
    for n in args.ranks:
        row=audit(n,args.output);results.append(row);print(json.dumps(row),flush=True)
        (args.output/'weyl_audit.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':main()
