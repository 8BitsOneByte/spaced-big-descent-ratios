"""Certify the sign of the second derivative of the limiting length."""
from jump_check import uof,A,Q,g0,g0p,xof
from location import seeds

def gpp(t):
    s=1-5*t*t
    m=s+8*t
    b=t*m+3*s
    l=s*s+16*t
    return g0p(t)*b*b/(3*l)*((8-10*t)/m+2*(1+t)*(1-15*t)/b+
        10*t/s+2*t/(1-t*t)-(16-20*t*s)/l)

def interval(low,high):
    l,h=uof(low),uof(high)
    first=g0p(l).union(g0p(h))
    if low<Q(109381,1000000) and high>Q(109380,1000000):
        first=first.union(g0p(A('.15380580654378').union(A('.15380580654380'))))
    return first,gpp(l).union(gpp(h))

def sign(x,q):
    return g0(uof(x*(1-q)))+g0(uof(x*(1+q)))-2*g0(uof(x))

def verify(a,b,lo,hi):
    x=A(lo).union(A(hi))
    q=A(a).union(A(b))
    L,LL=interval(lo*(1-b),hi*(1-a))
    R,RR=interval(lo*(1+a),hi*(1+b))
    M,MM=interval(lo,hi)
    den=L+R-2*M+q*(R-L)
    if not den>0:return None
    slope=(R-L)/den
    num=LL*(-1-(1-q)*slope)**2+RR*(1-(1+q)*slope)**2-2*MM*slope**2
    if not num<0:return None
    return num/(2*den),slope/(2*x)

def check():
    assert sign(Q(114,1000),Q(2,5))>0
    w=seeds()
    def bracket(q):
        mean=Q(round(1e9/(1+3*w[round(float(q)*32768),0])),10**9)
        # Bisection is only a locator. Verify the two strict inequalities.
        l,h=mean-Q(1,10000),mean+Q(1,10000)
        assert sign(l,q)<0 and sign(h,q)>0
        for _ in range(21):
            c=(l+h)/2
            if sign(c,q)<0:l=c
            else:h=c
        assert sign(l,q)<0 and sign(h,q)>0
        return l,h
    def segment(a,b,la,hb,depth):
        test=verify(a,b,la,hb)
        if test is not None:
            return 1,depth,test[0]
        assert depth<20,(float(a),float(b))
        c=(a+b)/2
        l,h=bracket(c)
        k,d,x=segment(a,c,la,h,depth+1)
        n,e,y=segment(c,b,l,hb,depth+1)
        return k+n,max(d,e),x.union(y)
    a,b=Q(2,5),Q(1)
    k,d,curv=segment(a,b,bracket(a)[0],bracket(b)[1],0)
    print('Intervals',k,'maximum depth',d,'second derivative',float(curv.lower()),float(curv.upper()))
    for q in [Q(1),Q(62,125),Q(497,1000)]:
        u,v=bracket(q)
        ans=verify(q,q,u,v)
        print('q',str(q),'first derivative',ans[1].str(11))
        if q==1:assert -6<ans[1] and ans[1]<-5
        if q==Q(62,125):assert ans[1]>-1
        if q==Q(497,1000):assert ans[1]<-1
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    check()
