"""Compute the leading transition curve by nested resultants.
Specializations are checked by independent modular degrees and factorization over Q."""
import sys
from pathlib import Path
from flint import fmpz_mpoly_ctx
from time import monotonic
def run():
    t=monotonic()
    ctx=fmpz_mpoly_ctx.get(['x','b','a','c','p','y'])
    x,b,a,c,p,y=ctx.gens()
    A=(y-1)*(y*y+3*y-3)
    B=2*y*y*(4-y)
    P=3*y-y*y-1
    def base(v,w):return (A-v*B).resultant(y**3-w*P**2,'y')
    l=base(x-b,a)
    r=base(x+b,c)
    mid=base(x,p)
    print('one column',mid,flush=True)
    pair=l.resultant(a*c-p*p,'a').resultant(r,'c')
    print('pair',pair.degrees(),len(pair),round(monotonic()-t,2),flush=True)
    full=mid.resultant(pair,'p')
    print('full',full.degrees(),len(full),full.total_degree(),round(monotonic()-t,2),flush=True)
    assert full.total_degree()==107
    scale,fac=full.factor()
    assert len(fac)==2
    for f,e in fac:
        print('factor',e,f.degrees(),f.total_degree(),len(f),max(abs(int(c)).bit_length() for c in f.coeffs()),str(f) if len(f)<10 else '',flush=True)
        if f.total_degree()==101:curve=f
        else:assert f==b and e==6
    assert full==scale*curve*b**6
    print('constant term',curve.to_dict().get((0,0,0,0,0,0),0))
    assert curve.to_dict().get((0,0,0,0,0,0),0)!=0
    from flint import fmpz_poly, nmod_poly
    X=fmpz_poly([0,1])
    def section(A,B):
        pp=[fmpz_poly([1])]
        for _ in range(66):pp.append(pp[-1]*(A*X+B))
        return sum((int(h)*pp[n[1]]*X**n[0] for n,h in curve.to_dict().items()),fmpz_poly())
    import sympy as sp
    for A,B in [(2,3),(1,2),(3,4)]:
        J=section(A,B)
        if J.degree()!=101:continue
        print('section',A,B,'content',J.content(),'Q factors',[(p.degree(),e) for p,e in J.factor()[1]],flush=True)
        for p in sp.primerange(11,20000):
            K=nmod_poly(J.coeffs(),p)
            if K.degree()!=101:continue
            Xp=nmod_poly([0,1],p)
            if (Xp.pow_mod(p,K)-Xp).gcd(K).degree()>0: continue
            if Xp.pow_mod(p**101,K)==Xp:
                print('irreducible section',A,B,'prime',p,flush=True)
                return curve
    print('time',round(monotonic()-t,2))
    raise ArithmeticError('irreducibility not certified')
if __name__=='__main__':run()
