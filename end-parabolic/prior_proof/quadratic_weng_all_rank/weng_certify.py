from flint import arb,acb,arb_poly,acb_series,ctx
from fractions import Fraction
import json,math,time

ctx.prec=256

def Lambda_real(j):
    s=arb(j)
    return (s/2).gamma()*(-s*arb.pi().log()/2).exp()*s.zeta()

def Xi(s):
    s=acb(s)
    zd=acb_series([s],prec=1).zeta(deflate=True)[0]
    return 2*(1+s/2).gamma()*(-s*arb.pi().log()/2).exp()*(1+(s-1)*zd)

def build(N):
    v=[arb(1)]*(N+1); a=[None]*(N+1); L=[None]*(N+1)
    for j in range(1,N+1):
        if j>1:v[j]=v[j-1]*Lambda_real(j)
        a[j]=[arb(0)]*(j+1);L[j]=[arb(0)]*(j+1)
        a[j][j]=v[j];L[j][j]=arb(1)
        for d in range(1,j):
            a[j][d]=-v[d]*sum((a[j-d][b]/(d+b) for b in range(1,j-d+1)),arb(0))
            L[j][d]=v[d]*v[j-d]/v[j]*sum((L[j-d][b]/(d+b) for b in range(1,j-d+1)),arb(0))
    return v,a,L

def qarb(q): return arb(q.numerator)/q.denominator if isinstance(q,Fraction) else arb(q)

def error(n,sigma,v,L):
    m=n-1
    def C(p,q):return qarb(max(Fraction(1),abs((sigma-p)/(sigma-q))))
    end=sum((L[m][d]*C(n,d+1) for d in range(1,m)),arb(0))
    inside=arb(0)
    for k in range(1,m//2+1):
        l=m-k;f=arb(1)/2 if k==l else arb(1)
        aa=sum((L[k][d]*C(0,k-d) for d in range(1,k+1)),arb(0))
        bb=sum((L[l][d]*C(n,k+1+d) for d in range(1,l+1)),arb(0))
        inside+=f*v[k]*v[l]/v[m]*aa*bb*C(1,k+1)/qarb(abs(sigma-k))
    return end+inside

def half_polys(n,a,centered=True):
    m=n-1; polys=[]
    c=arb(n)/2 if centered else arb(0)
    def basis(exclude):
        p=arb_poly([1])
        for j in range(n+1):
            if j not in exclude:p*=arb_poly([c-j,1])
        return p
    p=arb_poly([0])
    for b in range(1,m+1):p+=basis({0,1,1+b})*a[m][b]
    polys.append(p)
    for k in range(1,m//2+1):
        l=m-k;p=arb_poly([0])
        for d in range(1,k+1):
            for b in range(1,l+1):
                p-=basis({k-d,k,k+1,k+1+b})*(a[k][d]*a[l][b])
        if k==l:p*=arb(1)/2
        polys.append(p)
    return polys

def big_radius(polys):
    d=polys[0].degree();c=polys[0][d]
    assert c>0
    coeffs=[abs(polys[0][j])+sum((abs(p[j]) for p in polys[1:]),arb(0)) for j in range(d)]
    def good(R):return c>sum((coeffs[j]/arb(R)**(d-j) for j in range(d)),arb(0))
    R=1
    while not good(R):R*=2
    return R

def jeval(n,ps,z):
    x=acb(z)+arb(n)/2
    xx=Xi(x)
    return sum((p(acb(z))*Xi(x-k)/xx for k,p in enumerate(ps)),acb(0))

if __name__=='__main__':
    import sys
    v,a,L=build(128)
    if len(sys.argv)>1 and sys.argv[1]=='finite_bounds':
        actual=[None]+[[abs(x)/v[j] for x in a[j]] for j in range(1,129)]
        report=[]
        for n in range(20,128):
            sigmas=[Fraction(n,2)] if n%2 else [Fraction(n,2)-Fraction(1,4),Fraction(n,2)+Fraction(1,4)]
            vals=[error(n,s,v,actual if n<29 else L) for s in sigmas]
            assert all(z<arb(403)/1000 for z in vals),(n,vals)
            report.append({'rank':n,'bound':[str(z) for z in vals]})
        print(json.dumps(report,indent=2))
    else:
        for n in range(3,20):
            ps=half_polys(n,a)
            print(n,'degrees',[p.degree() for p in ps], 'center',jeval(n,ps,0), 'R',big_radius(ps),flush=True)
