"""First strict rise for 1<=j<60 at all permissible slacks."""
from concavity import column
from math import factorial
from probe import B
def test(j,e):
    k=j+e
    n=3*j+1+2*e
    def shift(l):
        p=column(l,n)
        q=column(l+2,n+3)
        for z in [0,1,23]:
            r=2*(n+z)-2-3*l
            assert p(z)==factorial(l)*B(r,l)
            assert q(z)==factorial(l+2)*B(r,l+2)
        return q,p*(l+1)*(l+2)
    x,y=shift(k-j)
    a,b=shift(k)
    f,g=shift(k+j)
    p=x*f*b*b-y*g*a*a
    return p.degree(),min(p.coeffs())>0
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    data=[(j,e,*test(j,e)) for j in range(1,60) for e in range(2)]
    print('Pairs',len(data),'nonpositive',[(j,e,d) for j,e,d,b in data if not b])
    assert all(b for j,e,d,b in data)
    assert 98**2*32**2*60**2>54*205**2*100**2
