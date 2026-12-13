"""Compute the continuum peak and its constant correction, for plots and search seeds."""
import mpmath as m
def xof(u):
    s=1-5*u*u
    return u*(s+8*u)/(u*(s+8*u)+3*s)
def uof(x):
    return m.findroot(lambda u:xof(u)-x,x/(m.mpf('0.344')+m.mpf('3.4')*x)**m.mpf('0.76') if x>0 else 0)
def entries(x):
    u=uof(x)
    s=1-5*u*u
    M=s+8*u
    LL=s*s+16*u
    L=(1-u*u)*LL
    f=m.atanh(u)+m.log((1-u*u)/s)
    xp=3*LL/(u*M+3*s)**2
    fp=M/(s*(1-u*u)*xp)
    mup=(3/(1+u)+((8-10*u)/M+10*u/s+2*u/(1-u*u)-(16-20*u*s)/LL)/2)/xp
    return 2*f,2*fp,-6*x*(fp+mup)
def location(q):
    q=m.mpf(q) or m.mpf('1e-12')
    def values(x):
        L,C,R=[entries(x*h) for h in (1-q,1,1+q)]
        a=[l-2*c+r for l,c,r in zip(L,C,R)]
        a[1]+=q*(R[1]-L[1])
        return a
    x=m.findroot(lambda v:values(v)[0]/q**2,(m.mpf('.108'),m.mpf('.157')),tol=m.mpf('1e-19'))
    _,d,h=values(x)
    return x,(1/x-1)/3,h/(3*x*d)
def seeds():
    import numpy as np
    m.mp.dps=52
    from numpy.polynomial import Chebyshev as C
    qs=(1+np.cos(np.pi*(np.arange(65)+.5)/65))/2
    ar=np.array([[float(t) for t in location(float(q))] for q in qs])
    mesh=np.linspace(0,1,32769)
    return np.column_stack([C.fit(qs,col,54,domain=[0,1])(mesh) for col in ar.T[1:]]).astype(np.float64)
if __name__=='__main__':
    m.mp.dps=55
    for q in range(11):
        a=location(m.mpf(q)/10)
        print(q,*[m.nstr(t,14) for t in (*a,3/(2*a[0]),(5+3*a[2])/2)])
