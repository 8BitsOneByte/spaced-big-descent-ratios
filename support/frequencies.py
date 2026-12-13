"""Directed enclosures for the gap drop laws and a comparison to finite rows."""
from curvature import Q,sign,verify,A
from location import location
import mpmath as mp
import sys
import numpy as np
import jump_check,curvature
from functools import lru_cache
from location import uof as numerical_u

@lru_cache(None)
def accurate_u(x):
    if x==0:return A(0)
    val=numerical_u(mp.mpf(int(x.p))/int(x.q))
    p=Q(int(val*10**33),10**33)
    l,h=p-Q(1,10**32),p+Q(1,10**32)
    assert jump_check.xof(l)<x<jump_check.xof(h)
    return A(l).union(A(h))
curvature.uof=accurate_u

def bound(q):
    qf=mp.mpf(int(q.p))/int(q.q)
    mean=Q(int(location(qf)[0]*10**20),10**20)
    l,h=mean-Q(1,10**19),mean+Q(1,10**19)
    assert sign(l,q)<0 and sign(h,q)>0
    return -verify(q,q,l,h)[1],1/(2*A(l).union(A(h)))

def compute():
    mp.mp.dps=55
    vals=[(A(0),A(1)/(2*A('.10938084656','1e-11')))]
    um=accurate_u(Q(10938084655,10**11))
    up=accurate_u(Q(10938084657,10**11))
    from curvature import gpp
    assert gpp(um)<0 and gpp(up)>0
    for i in range(1,6):
        l,r=Q(2,5),Q(1)
        for _ in range(38):
            m=(l+r)/2
            s,t=bound(m)
            if s<i:l=m
            else:
                assert s>i
                r=m
        vals.append((A(l).union(A(r)),bound(l)[1].union(bound(r)[1])))
    vals.append((A(1),bound(Q(1))[1]))
    tails=[A(1)]
    for i in range(6):
        l,ll=vals[i]
        r,rr=vals[i+1]
        tails.append(1-r+ll-rr-i*(r-l))
    tails.append(A(0))
    p=[x-y for x,y in zip(tails,tails[1:])]
    for i in range(7):
        print('drop',3*i,'q',vals[i][0].str(12),'probability',p[i].str(12))
    print('distinct length slope',tails[1].str(12))
    return np.array([float(t) for t in p])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    law=compute()
    if len(sys.argv)>1:
        rows=np.load(sys.argv[1],allow_pickle=False)
        results=[]
        for a in range(2,(len(rows)-3)//3+1):
            d=-np.diff(rows[3*a+2,1:a+1])
            assert np.all(d%3==0) and min(d)>=0 and max(d)<=18
            freq=np.bincount(d//3,minlength=7)
            results.append(freq-a*law)
            if a in [80,900,999]:print('a',a,'counts',freq.tolist())
        print('largest observed absolute deviations from a times the probabilities')
        print(np.max(np.abs(results),axis=0))
