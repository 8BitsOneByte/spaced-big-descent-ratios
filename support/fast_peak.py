"""Interval peak witnesses. Inconclusive intervals are never classified as ties."""
import argparse,json
from functools import lru_cache
import mpmath as mp
from growth_check import B,u,logarithm,coefficients
from flint import arb as R,ctx,arb_poly
from location import entries

@lru_cache(None)
def polys():
    x=coefficients(6)
    a,b=[logarithm(i[1]) for i in x[:2]]
    out=[]
    for i in range(1,7):
        p,t=divmod(b[i]-a[i],u**i)
        if t or p[0]: raise ArithmeticError('Polynomial cancellation failed')
        out.append((p*B**i).coeffs())
    return out

def equation(t,w,D):
    return (D-w)*t*(1+8*t-5*t*t)-3*w*(1-5*t*t)

def saddle(w,D):
    if w==0:return R(0)
    t=(R(w)/D).mid()
    for i in range(ctx.prec.bit_length()+4):
        deriv=(D-w)*(1+16*t-15*t*t)+30*w*t
        t=(t-equation(t,w,D)/deriv).mid()
    h=R(2)**(36-ctx.prec)
    left,right=t-h,t+h
    if not (left>0 and right<R('.288') and
            equation(left,w,D)<0 and equation(right,w,D)>0):
        raise ArithmeticError('Root isolation failed')
    return left.union(right)

def step(r,j,k):
    if not __debug__:raise RuntimeError('Enable assertions')
    D=3*k+r
    if k<j or j<1 or 3*j>r or (k+r)%2:raise ValueError('Invalid ray')
    if D<156250 or 10*r<D or 25*r>4*D:raise ValueError('Outside the certified band')
    ctx.prec=5*D.bit_length()+128
    h=[arb_poly([R(c) for c in row]) for row in polys()]
    def factor(w):
        if w==0:return R(0)
        t=saddle(w,D)
        s=1-5*t*t
        y=1/(D*s*(1-t*t)*(s*s+16*t)**3)
        z=(((1+t)**3*(1-t))/(s*s)).log()
        z+=sum(f(t)*y**i for i,f in enumerate(h,1))
        radius=R(500000000000)/D**7 if 200*w>=3*D else R(40)/D**2
        return z+R(0,radius)
    return factor(r-3*j)+factor(r+3*j)-2*factor(r)

def proposal(r,j):
    # This is only a locator. Two rigorous inequalities are required afterwards.
    with mp.workprec(4*r.bit_length()+140):
        q=mp.mpf(3*j)/r
        def residual(x):
            a,b,c=[entries(t*x) for t in [1-q,1,1+q]]
            v=[i+k-2*l for i,l,k in zip(a,b,c)]
            v[1]+=q*(c[1]-a[1])
            return v
        x=mp.findroot(lambda t:residual(t)[0]/q**2,(mp.mpf('.108'),mp.mpf('.157')),
                      tol=mp.mpf(2)**(-r.bit_length()-24),verify=False,maxsteps=80)
        _,d,h=residual(x)
        km=r*(1/x-1)/3+h/(3*x*d)+1
        return 2*int(mp.nint((km-r%2)/2))+r%2

def witness(r,j,k):
    l=step(r,j,k-2)
    h=step(r,j,k)
    return l,h

def certify(r,j,k=None):
    if r<25000 or j<1 or 3*j>r:raise ValueError('Require r >= 25000 and 1 <= 3j <= r')
    k=proposal(r,j) if k is None else k
    for t in [k,k-2,k+2]:
        l,h=witness(r,j,t)
        if l>0 and h<0:
            return dict(slack=r,gap=j,certified=True,column=t,length=(3*t+r+2)//2,
                         preceding_log_step=l.str(14),following_log_step=h.str(14))
    return dict(slack=r,gap=j,certified=False,trial_column=k,
                note='No conclusion. Refine the bounds or use the exact count algorithm.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument('--slack',type=int)
    group.add_argument('--distance',type=int)
    p.add_argument('--gap',type=int,required=True)
    p.add_argument('--column',type=int,help='Optional trial column near the maximum')
    args=p.parse_args()
    r=3*args.distance+2 if args.slack is None else args.slack
    try:print(json.dumps(certify(r,args.gap,args.column),indent=2))
    except ValueError as e:p.error(str(e))
