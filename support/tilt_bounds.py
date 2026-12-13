"""Derivative bounds for the tilted optimal length profiles."""
from growth_check import *
def run():
    h,gd=formulas()
    stats=[]
    val=lambda u:A(u)/B(u)
    for i in range(288):
        l=Q(i,1000)
        r=Q(i+1,1000)
        jl,_=bound(J,l,r)
        ll,_=bound(L0,l,r)
        def est(k):
            return sum(i*norm(p,l,r)*R**i/(jl**a*ll**b)
                for i,(p,a,b) in enumerate(gd[k-1]) if i)
        f=est(1);g=est(2)
        assert f<Q(5,10000) and g<Q(1,10)
        if l>=Q(35,1000):assert g<Q(1,100)
        t=0
        if val(r)>=Q(9,100) and val(l)<=Q(128,1000):
            t=-combine(gd[3],l,r)[0]
            assert t<1800
        if val(r)>=Q(918,10000) and val(l)<=Q(126,1000):
            assert combine(gd[2],l,r)[0]>23
        if val(r)>=Q(10,100) and val(l)<=Q(105,1000):
            assert combine(gd[1],l,r)[1]<Q(-1,100)
        stats.append((float(f),float(g),float(g) if l>=Q(35,1000) else 0,float(t)))
    print('288 derivative intervals',*[max(v) for v in zip(*stats)])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    run()
