"""Sign and second derivative certificates along lines of integral tilt."""
from jump_check import A,Q,H,uof,unit,g0p,g1,g1p,small,ds
from curvature import gpp
from location import seeds
from time import monotonic
from functools import lru_cache
Windows=[(4850,5070),(7600,7770),(8890,8970),(9510,9570),(9850,9880)]
def slope(l,r,L,U,m):
    x=A(L).union(A(U))
    b=x*A(l).union(A(r))
    h,k=[],A(0)
    for t,w in [(-1,1),(0,-2),(1,1)]:
        a,c=L*min(1+t*l,1+t*r),U*max(1+t*l,1+t*r)
        v=A(a).union(A(c))
        lo,hi=uof(a),uof(c)
        u=lo.union(hi)
        gp=g0p(lo).union(g0p(hi))
        if a<Q(109381,1000000) and c>Q(109380,1000000):
            gp=gp.union(g0p(A('.15380580654378').union(A('.15380580654380'))))
        p=3*t+6*m*v
        h.append(gp+ds)
        k+=w*(p*g1p(u)+6*m*g1(u))
    h=6*m*x*(h[0]+h[2]-2*h[1])+(3+6*m*b)*(h[2]-h[0])
    return (h+unit*k+24*m*small-4*b*(3+6*m*b)*A(0,'.00001'))/(2*b*b)
def verify():
    begin=monotonic()
    w=seeds()
    def rough(q):return Q(round(1e7/(1+3*w[round(float(q)*32768),0])),10**7)
    @lru_cache(None)
    def bracket(q):
        for step in (1,2,4,8,16,32,64):
            l,r=rough(q)-Q(step,100000),rough(q)+Q(step,100000)
            assert Q(1,10)<l<r<Q(16,100)
            if H(l,q)<A('-.00001') and H(r,q)>A('.00001'):return l,r
        raise ArithmeticError(float(q))
    assert H(Q(112,1000),Q(1,8))>A('.001')
    for m,(i,j) in enumerate(Windows,1):
        a,b=Q(i,10000),Q(j,10000)
        todo=[(Q(1,8),a,1,0),(b,Q(1),-1,0)]
        stats=[]
        while todo:
            l,r,s,k=todo.pop()
            L,U=bracket(l)[0],bracket(r)[1]
            val=s*slope(l,r,L,U,m)
            if val>A('.2'):
                stats.append((k,float(val.lower())))
            else:
                assert k<22,(m,float(l),float(r),val)
                c=(l+r)/2
                todo.extend([(l,c,s,k+1),(c,r,s,k+1)])
        print('m',m,'sign intervals',len(stats),'depth',max(s[0] for s in stats),
              'margin',min(s[1] for s in stats),flush=True)
        # For every possible valley, extend by two grid points at both ends.
        a-=Q(3,10000);b+=Q(3,10000)
        L,U=bracket(a)[0]-Q(8,100000),bracket(b)[1]+Q(8,100000)
        print('x-range',float(L),float(U),'min v',float(L*(1-b)),flush=True)
        assert L>Q(1,10) and U<Q(16,100)
        if m<=2:assert L*(1-b)>=Q(15,1000)
        if m==3:assert L*(1-b)>=Q(12,1000)
        val=A(0)
        for t,wt in [(-1,1),(0,-2),(1,1)]:
            l=L*min(1+t*a,1+t*b)
            r=U*max(1+t*a,1+t*b)
            v=A(l).union(A(r))
            p=3*t+6*m*v
            g=gpp(uof(l)).union(gpp(uof(r)))
            g+=A(0,'.01' if l>=Q(15,1000) else '.1')
            val+=wt*(p*p*g+12*m*p*A(0,'.0005')+(6*m)**2*A(0,A(5000)/156250**2))
        print('second derivative upper bound',float(val.upper()),flush=True)
        assert val<(-1 if m<=2 else -75 if m==3 else -190)
        assert L>U*Q(98,100)
    print('Tilt certificates passed',round(monotonic()-begin,2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    verify()
