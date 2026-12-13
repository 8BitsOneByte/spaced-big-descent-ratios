"""Derivative certificates for a strictly concave curve before rounding."""
from growth_check import *
import csv
def run():
    h,gd=formulas()
    def val(u):return A(u)/B(u)
    stats=[]
    for i in range(288):
        l,r=Q(i,1000),Q(i+1,1000)
        jl,_=bound(J,l,r)
        ll,_=bound(L0,l,r)
        def dz(order,n):
            return sum((i if n==1 else i*(i-1))*norm(p,l,r)*R**i/(jl**a*ll**b)
                for i,(p,a,b) in enumerate(gd[order-1]) if i>=n)
        d=dz(2,1)
        lo,hi=combine(gd[2],l,r)
        assert lo>5 and d<Q(1,10),(float(l),float(lo),float(d))
        if val(r)>=Q(6,100) and val(l)<=Q(16,100):
            z=dz(3,1)
            assert hi<160 and z<Q(16,1000) and dz(2,2)<Q(1,2)
        else:z=hi=0
        stats.append((float(lo),float(d),float(z),float(hi)))
    vals=list(zip(*stats))
    print('Third derivative lower',min(vals[0]),'mixed bounds and upper',*[max(row) for row in vals[1:]])
    with open('small-growth.csv',encoding='ascii') as f:
        widths=[int(row['strict_upper_bound']) for row in csv.DictReader(f)]
    assert len(widths)==1802 and max(widths)<=12
    print('Small growth coefficient bound',max(widths))
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    run()
