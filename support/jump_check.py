"""Directed enclosures of directional derivatives at all possible crossings."""
from weighted_series import arb as A,ctx,Q
from functools import lru_cache
from time import monotonic
ctx.prec=175
D=156250
R=A(1)/D
unit=A(0).union(R)
small=A(0,1000*R*R)
ds=A(0,100000*R*R)
def xof(t):
    a=t*(1+8*t-5*t*t)
    return a/(a+3*(1-5*t*t))
@lru_cache(None)
def uof(v):
    if v==0:return A(0)
    l=0.;r=.3
    q=float(v)
    for k in range(56):
        m=(l+r)/2
        if xof(m)<q:l=m
        else:r=m
    u=A(str(l))-A('1e-14');w=A(str(r))+A('1e-14')
    assert xof(u)<A(v)<xof(w)
    return u.union(w)
def g0(u):
    return (((1+u)**3*(1-u))/(1-5*u*u)**2).log()
def g0p(u):
    a=u*(1+8*u-5*u*u)
    s=1-5*u*u
    return 2*(s+8*u)*(a+3*s)**2/(3*s*(1-u*u)*(s*s+16*u))
def g1(u):
    s=1-5*u*u
    N=1+u*(15+u*(-25+25*u))
    F=-7+u*(-45+u*(-10+u*(200+u*(-375+125*u))))
    return -32*u*u*(5*u-3)*F/(s*N*N)
def g1p(u):
    s=1-5*u*u
    N=1+u*(15+u*(-25+25*u))
    F=-7+u*(-45+u*(-10+u*(200+u*(-375+125*u))))
    f=-45+u*(-20+u*(600+u*(-1500+625*u)))
    p=-32*(u*(15*u-6)*F+u*u*(5*u-3)*f)/(s*N*N)
    b=u*(s+8*u)+3*s
    return (p-g1(u)*(-10*u/s+2*(15-50*u+75*u*u)/N))*b*b/(3*(s*s+16*u))
def H(x,q):
    b=x*q
    l,t,r=[uof(v) for v in (x-b,x,x+b)]
    return ((g0(l)+g0(r)-2*g0(t))+(g1(l)+g1(r)-2*g1(t))*unit+4*small)/(2*A(b)**2)
def range_data(l,r):
    a,b=uof(l),uof(r)
    u=a.union(b)
    g=g0p(a).union(g0p(b))
    if l<Q(109381,1000000) and r>Q(109380,1000000):
        g=g.union(g0p(A('.15380580654378').union(A('.15380580654380'))))
    return g+unit*g1p(u)+ds, g1(u)
def lower(A0,B0,L,U,steps):
    # x in [L,U], q in [A0,B0]
    x=A(L).union(A(U))
    b=x*A(A0).union(A(B0))
    l,gl=range_data(L*(1-B0),U*(1-A0))
    c,gc=range_data(L,U)
    r,gr=range_data(L*(1+A0),U*(1+B0))
    E=A(0,'0.00001')
    margins=[]
    for p,s,d in steps:
        px=p+d*x
        pb=s+d*b
        val=px*(r+l-2*c)+pb*(r-l)+d*(unit*(gl+gr-2*gc)+4*small)-4*b*pb*E
        margins.append(val/(2*b*b))
    return margins
def run():
    t=monotonic()
    from location import seeds
    w=seeds()
    assert H(Q(12,100),Q(1,8))>A('.01')
    todo=[(Q(i,128),Q(i+1,128),0) for i in range(16,128)]
    short=[(0,3,36),(3,0,-24),(-3,0,54)]
    tight=[(3,3,-18),(-3,-3,24)]
    stats=[]
    def rough(q):return Q(round(1e7/(1+3*w[round(float(q)*32768),0])),10**7)
    while todo:
        a,b,d=todo.pop()
        for j in [1,2,4,8,16,32,64,128]:
            L,U=rough(a)-Q(j,100000),rough(b)+Q(j,100000)
            assert Q(1,10)<L<U<Q(16,100)
            if H(L,a)<A('-.00001') and H(U,b)>A('.00001'):break
        else:raise ArithmeticError((a,b))
        vals=lower(a,b,L,U,short+(tight if b>=Q(9999,10000) else []))
        if all(v>A('.5') for v in vals):
            stats.append((d,j,min(float(v.lower()) for v in vals)))
        else:
            assert d<14,(float(a),float(b),float(L),float(U),vals)
            m=(a+b)/2
            todo.extend([(a,m,d+1),(m,b,d+1)])
    print('verified intervals',len(stats),'max depth',max(s[0] for s in stats),'max pad',max(s[1] for s in stats),
          'least lower bound',min(s[2] for s in stats),'time',round(monotonic()-t,2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    run()
