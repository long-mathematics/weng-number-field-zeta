"""Rigorous quadratic-discriminant envelope for the Weng half-sum.

The input is a lower bound D0 for an absolute fundamental discriminant,
and parity a=0 (real quadratic) or a=1 (imaginary quadratic).
Ramaré, Acta Arith. 100 (2001), Corollary 1 gives
L(1,chi) <= log(D)/2 + a*(5/2-log(6)).

All other special-function inequalities are Euler-product inequalities
or the completed-L zero-strip comparison described in the companion note.
Every printed value is an Arb enclosure of an explicit positive upper bound,
not an enclosure of the actual field's coefficient.
"""

from fractions import Fraction
from flint import arb, ctx
from weng_certify import build, qarb
import json
import sys

ctx.prec = 256


def envelope(D0, parity, maxrank=28):
    assert D0 >= 8 and parity in (0, 1)
    m = maxrank - 1
    vq, _, _ = build(m)
    GG = [arb(1)] * (m + 1)
    zz = [arb(0)] * (2*m + 1)
    for h in range(2, 2*m+1):
        zz[h] = arb(h).zeta()
    base_gamma = (arb(1+parity)/2).gamma()
    for h in range(2, m+1):
        GG[h] = GG[h-1] * (arb(h+parity)/2).gamma()/base_gamma
    UU = arb(D0).log()/2
    if parity:
        UU += arb(5)/2 - arb(6).log()
    R = {}
    for total in range(2, m+1):
        for i in range(1, total):
            j = total-i
            aa, bb = min(i,j), max(i,j)
            LR = arb(1)
            for h in range(2, aa+1):
                LR *= zz[h]
            for h in range(bb+1, total+1):
                LR *= zz[h]/zz[2*h]
            qq = vq[i]*vq[j]/vq[total]
            dd = (qq*UU*((arb.pi()/D0)**(arb(i*j)/2))
                  *GG[i]*GG[j]/GG[total]*LR)
            # Both choices are valid upper bounds. A strict comparison
            # simply chooses the smaller when its ordering is certified.
            R[i,j] = dd if dd < qq else qq
    L = [None] * (m+1)
    for j in range(1,m+1):
        L[j] = [arb(0)]*(j+1)
        L[j][j] = arb(1)
        for d in range(1,j):
            L[j][d] = R[d,j-d]*sum(
                (L[j-d][b]/(d+b) for b in range(1,j-d+1)),arb(0))
    return R,L


def error(n,sigma,R,L):
    m=n-1
    def CC(p,q):
        return qarb(max(Fraction(1),abs((sigma-p)/(sigma-q))))
    out=sum((L[m][d]*CC(n,d+1) for d in range(1,m)),arb(0))
    for k in range(1,m//2+1):
        ll=m-k
        eta=arb(1)/2 if k==ll else arb(1)
        aa=sum((L[k][d]*CC(0,k-d) for d in range(1,k+1)),arb(0))
        bb=sum((L[ll][d]*CC(n,k+1+d) for d in range(1,ll+1)),arb(0))
        out += eta*R[k,ll]*aa*bb*CC(1,k+1)/qarb(abs(sigma-k))
    return out


def certify(D0,parity,maxrank=28,assert_success=True):
    R,L=envelope(D0,parity,maxrank)
    out=[]
    for n in range(3,maxrank+1):
        if n==3:
            # Count to the right of Re(x)=1. This contains the right
            # half-plane of interest but has the same model count (one).
            vals=[arb(3)*R[1,1]/2]
            lines=['1 (rank-three auxiliary line)']
        else:
            sigmas=([Fraction(n,2)] if n%2 else
                    [Fraction(n,2)-Fraction(1,4),Fraction(n,2)+Fraction(1,4)])
            vals=[error(n,s,R,L) for s in sigmas]
            lines=[str(s) for s in sigmas]
        if assert_success:
            assert all(v<1 for v in vals),(D0,parity,n,vals)
        out.append({'rank':n,'lines':lines,'bounds':[str(v) for v in vals],
                    'pass':all(v<1 for v in vals)})
    return {'minimum_discriminant':D0,'parity':parity,
            'precision_bits':ctx.prec,'r11_bound':str(R[1,1]),'ranks':out}


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O; assertions are required.')
    if len(sys.argv)>1:
        D0=int(sys.argv[1]);parity=int(sys.argv[2])
        print(json.dumps(certify(D0,parity),indent=2))
    else:
        print(json.dumps([certify(4096,0),certify(2048,1)],indent=2))
