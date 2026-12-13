"""Exact rational checks of the normalized series. No sampling."""
from weighted_series import *

def abs_poly(p):
    return P([abs(a) for a in p.coeffs()])

def bound(p,a,b):
    q=p(u+a)
    err=abs_poly(q)(b-a)-abs(q[0])
    return q[0]-err,q[0]+err
def norm(p,a,b):
    v,w=bound(p,a,b)
    return max(abs(v),abs(w))

def run():
    t=monotonic()
    X=coefficients(18)
    c=weight(X,2,18)
    assert all(not a for a in c[:3])
    cn=[divmod(a,u**4) for a in c]
    assert not any(b for a,b in cn)
    print('Four powers of u removed through degree 18. Time',round(monotonic()-t,2),flush=True)
    # translate with rational coefficients on short intervals
    todo=[(Q(0),Q(56,125),0)]
    checked=[]
    while todo:
        a,b,d=todo.pop()
        l,h=bound(Z,a,b)
        e,f=bound(E,a,b)
        if l>0 and e>0:
            low=bound(cn[3][0],a,b)[0]/(h**6*f**3)
            if low>100:
                rem=sum(norm(cn[i][0],a,b)/(l**6*e**i*1000**(i-3)) for i in range(4,19))
                if low-rem>100:
                    high=max(sum(norm(ti,a,b)*(Q(1,50)/e)**i for i,ti in enumerate(v)) for row in X for v in row)
                    if high<Q(3,2):
                        checked.append((float(low-rem),float(high),d))
                        continue
        assert d<17,(a,b,d)
        m=(a+b)/2
        todo+= [(a,m,d+1),(m,b,d+1)]
    print('Certified intervals',len(checked),'min margin',min(v[0] for v in checked),
      'max amp norm',max(v[1] for v in checked),'max depth',max(v[2] for v in checked),
      'time',round(monotonic()-t,2),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    run()
