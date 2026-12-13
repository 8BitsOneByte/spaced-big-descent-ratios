"""Rational certificates for gap ordering. Error bounds use the unit 1/(2n-2)."""
from weighted_series import *
from weight_check import bound,norm
from fractions import Fraction
A=u*M
B=A+3*s
J=s*(1-u*u)
W=J*L0**3
D=156250
R=Q(1,D)
def logarithm(a):
    b=[P()]
    for i in range(1,len(a)):
        b.append(a[i]-sum((b[k]*k*a[i-k] for k in range(1,i)),P())/i)
    return b
def der(row):
    p,a,b=row
    return (B**2*(J*L0*p.derivative()-
        (a*J.derivative()*L0+b*J*L0.derivative())*p)/3,a+1,b+2)
def formulas():
    X=coefficients(18)
    logs=[logarithm(row[1]) for row in X[:2]]
    h=[P()]
    for i in range(1,19):
        p,e=divmod(logs[1][i]-logs[0][i],u**i)
        assert not e and not p[0]
        h.append(p*B**i)
    N=25*u**3-25*u**2+15*u+1
    f=125*u**5-375*u**4+200*u**3-10*u**2-45*u-7
    assert h[1]*s*N**2==-32*u*u*(5*u-3)*f*W
    gd=[[(2*M*B**2/3,1,1)]+[der((h[i],i,3*i)) for i in range(1,7)]]
    for order in (2,3,4):
        gd.append([der(v) for v in gd[-1]])
    return h,gd
def combine(row,l,r):
    jl,jh=bound(J,l,r)
    ll,lh=bound(L0,l,r)
    assert jl>0 and ll>0
    p,a,b=row[0]
    c,d=bound(p,l,r)
    e,f=jl**a*ll**b,jh**a*lh**b
    low=min(c/e,c/f)
    high=max(d/e,d/f)
    rem=sum(norm(p,l,r)*R**i/(jl**a*ll**b) for i,(p,a,b) in enumerate(row) if i)
    return low-rem,high+rem
def run():
    start=monotonic()
    h,gd=formulas()
    val=lambda x:A(x)/B(x)
    assert val(Q(288,1000))>Q(32,100)
    assert val(Q(1,30))>Q(1802,D)
    assert val(Q(35,1000))<Q(15,1000)
    assert val(Q(1952,10000))>Q(16,100) and val(Q(202,1000))<Q(17,100)
    print('formulas passed',round(monotonic()-start,2),flush=True)
    # v<=.015 is contained in u<=.036. v>=.015 is contained in u>=.035.
    assert val(Q(36,1000))>Q(15,1000)
    # Bound every log coefficient separately on short rational intervals.
    todo=[(Q(i,1000),Q(i+1,1000),0) for i in range(288)]
    stats=[]
    while todo:
        l,r,d=todo.pop()
        wl,_=bound(W,l,r)
        rem=0;lowrem=0
        if l>=Q(35,1000):
            rem=sum(norm(h[i],l,r)*R**(i-4)/wl**i for i in range(7,19))
            # N/D=uLs/(Z^2 B)
            assert bound(100*u*L*s-Z**2*B,l,r)[0]>0
        if r<=Q(36,1000):
            lowrem=sum(norm(h[i],l,r)*R**(i-2)/wl**i for i in range(2,19))
        l3,h3=combine(gd[2],l,r)
        l4,h4=combine(gd[3],l,r)
        ok=rem*D**3<1600000000 and lowrem<8 and l3>0
        ok &= sum(i*norm(h[i],l,r)*R**(i-2)/wl**i for i in range(2,7))<1000
        jl,_=bound(J,l,r)
        ll,_=bound(L0,l,r)
        def high_der(order,first):
            return sum(i*norm(p,l,r)*R**(i-first)/(jl**a*ll**b)
                for i,(p,a,b) in enumerate(gd[order-1]) if i>=first)
        ok &= high_der(1,2)<100000
        if val(r)>Q(875,10000) and val(l)<Q(135,1000):
            ok &= h3<90 and l3>16 and high_der(2,1)*R<Q(1,50)
        if r<=Q(36,1000):
            ok &= norm(h[1],l,r)/wl<1
            if l>=Q(2,1000):ok &= bound(2000*u*L*s-Z**2*B,l,r)[0]>0
        if l<Q(196,1000):ok &= l3>16
        if r>Q(202,1000):ok &= h3<16
        if l<Q(202,1000):ok &= h4< -100
        if ok:
            stats.append((d,float(rem),float(lowrem),float(l3),float(h4)))
        else:
            assert d<16,(float(l),float(r),float(rem),float(lowrem),float(l3),float(h3),float(h4))
            m=(l+r)/2
            todo.extend([(l,m,d+1),(m,r,d+1)])
    print('boxes',len(stats),max(a[0] for a in stats),'high tail',max(a[1] for a in stats),'low tail',max(a[2] for a in stats),'min third',min(a[3] for a in stats),round(monotonic()-start,2),flush=True)
    assert val(Q(196,1000))>Q(16,100) and val(Q(202,1000))>Q(16,100)
    # Uniform localization near x=.10 and x=.16
    assert val(Q(145,1000))<Q(1,10) and val(Q(147,1000))>Q(101,1000)
    assert combine(gd[1],Q(145,1000),Q(147,1000))[1]<Q(-1,5)
    # Use Arb for log W and its first correction near .159..
    ctx.prec=160
    for l,r in [(Q(1944,10000),Q(1952,10000)),(Q(28728,100000),Q(288,1000))]:
        print('test',float(val(l)),float(val(r)))
    def theta(t):return (arb((1+t)**3*(1-t)/(1-5*t*t)**2)).log()
    def err(l,r):return sum(arb(norm(h[i],l,r)*R**i/bound(W,l,r)[0]**i) for i in range(1,7))
    assert val(Q(28728,100000))<Q(31996,100000)
    assert val(Q(1944,10000))<Q(15998,100000)
    test=theta(Q(28728,100000))-2*theta(Q(1952,10000))-err(Q(28728,100000),Q(288,1000))-2*err(Q(1944,10000),Q(1952,10000))
    print('high sign',test)
    assert test>arb('.001')
    assert val(Q(2865,10000))<Q(3184,10000)
    assert val(Q(1946,10000))>Q(15925,100000)
    test2=theta(Q(2865,10000))-2*theta(Q(1946,10000))-err(Q(2865,10000),Q(288,1000))-2*err(Q(1944,10000),Q(1946,10000))
    print('inner localization',test2)
    assert test2>arb('.001')
    assert (Q(3,6**19)+Q(10**35,1803**19))*(1803*1600)**2<1
    assert Q(10**36*100**4,1000**15)<1 and Q(10**36*2000**2,1000**17)<1
    assert 1600000000+Q(10**36*100**19,D**12)<5*10**11
    print('All growth checks passed')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    run()
