"""Rigorous zero counts for the remaining quadratic end-parabolic halves.

Integer-shift gamma quotients are evaluated as rising factorials.
Conjugation symmetry halves the rectangle boundary calculation; all
accepted image boxes still enclose entire continuous boundary segments.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import argparse,json,time
from flint import arb,acb,acb_series,ctx
from quadratic_lfunction import QuadL
from quadratic_certify import build_quad
from weng_certify import half_polys,big_radius

ctx.prec=256


def zeta_one(s):
    """Enclose (s-1) zeta(s), with its removable value at one."""
    s=acb(s)
    if s.contains(1):
        return 1+(s-1)*acb_series([s],prec=1).zeta(deflate=True)[0]
    return (s-1)*s.zeta()


def evaluate(n,ps,z,ql):
    z=acb(z)
    x=z+arb(n)/2
    denominator=zeta_one(x)*ql.L(x)
    base=arb(ql.q).sqrt()/arb.pi()
    if ql.a:base/=2
    out=ps[0](z)
    for k in range(1,len(ps)):
        s=x-k
        if ql.a:
            gamma_ratio=1/(s+1).rising(k)
        else:
            gamma_ratio=(s/x)/(s/2).rising(arb(k)/2)**2
        ratio=base**(-k)*gamma_ratio*zeta_one(s)*ql.L(s)/denominator
        out+=ps[k](z)*ratio
    return out


def certify(pair):
    ctx.prec=256
    D,n=map(int,pair)
    ql=QuadL(D)
    lam,v,a,L=build_quad(ql,n-1,fast=False)
    ps=half_polys(n,a)
    R=big_radius(ps)
    # Positive scaling improves interval sizes without changing zeros.
    scale=ps[0][n-2]
    assert scale>0
    ps=[p*(1/scale) for p in ps]
    points_cache={}
    stats={'boxes':0,'accepted':0,'max_depth':0}
    def at(z):
        if z not in points_cache:
            points_cache[z]=evaluate(n,ps,acb(z.real,z.imag),ql)
        return points_cache[z]
    def box(a,b):
        return acb(arb(a.real).union(arb(b.real)),
                   arb(a.imag).union(arb(b.imag)))
    def edge(a,b,depth=0):
        stats['boxes']+=1
        stats['max_depth']=max(stats['max_depth'],depth)
        whole=evaluate(n,ps,box(a,b),ql)
        if whole.is_finite() and not whole.contains(0):
            arg=(at(b)/at(a)).arg()
            if arg.is_finite() and abs(arg)<arb.pi()*arb(3)/4:
                stats['accepted']+=1
                return arg
        if depth>=70:raise RuntimeError(('depth',D,n,a,b,whole))
        c=(a+b)/2
        if c==a or c==b:raise RuntimeError(('midpoint stagnation',D,n,a,b))
        return edge(a,c,depth+1)+edge(c,b,depth+1)
    # Upper outer half of the full CCW rectangle: R -> R+iR -> iR -> 0.
    # The lower half is its reversed complex conjugate.  Since J is real,
    # both contribute the same argument increment.  Winding=upper/pi.
    vertices=[complex(R,0),complex(R,R),complex(0,R),complex(0,0)]
    start=time.monotonic()
    total=sum((edge(a,b) for a,b in zip(vertices,vertices[1:])),arb(0))/arb.pi()
    winding=total.unique_fmpz()
    assert winding is not None and int(winding)==(n-1)//2,(D,n,total,stats)
    return {'discriminant':D,'rank':n,'radius':R,'winding':int(winding),
            'winding_interval':str(total),'precision_bits':ctx.prec,
            'leading_coefficient':str(scale),'half_contour':True,**stats,
            'seconds':time.monotonic()-start}


def main():
    if not __debug__:raise RuntimeError('Run without -O; assertions are required.')
    p=argparse.ArgumentParser()
    p.add_argument('pairs',type=int,nargs='*')
    p.add_argument('--input',default='quadratic_contour_pairs.json')
    p.add_argument('--output',default='quadratic_contours.jsonl')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    if args.pairs:
        assert len(args.pairs)%2==0
        pairs=list(zip(args.pairs[::2],args.pairs[1::2]))
    else:pairs=json.loads(Path(args.input).read_text())
    existing=set()
    if args.resume and Path(args.output).exists():
        for line in Path(args.output).read_text().splitlines():
            r=json.loads(line);existing.add((r['discriminant'],r['rank']))
    pairs=[tuple(x) for x in pairs if tuple(x) not in existing]
    print('Contours to verify:',len(pairs),flush=True)
    with Path(args.output).open('a' if args.resume else 'w') as f,ProcessPoolExecutor(max_workers=args.workers) as pool:
        pending={pool.submit(certify,p):p for p in pairs}
        for i,future in enumerate(as_completed(pending),1):
            r=future.result()
            f.write(json.dumps(r)+'\n');f.flush()
            print(i,len(pairs),r['discriminant'],r['rank'],r['winding'],r['accepted'],round(r['seconds'],2),flush=True)


if __name__=='__main__':main()
