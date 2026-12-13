"""Fixed slack log coefficients in y=1/k and in h, with exact interpolation checks."""
import sympy as S
from fractions import Fraction as F
from math import comb, factorial
from itertools import product
v,r,j,k,h,c,x=S.symbols('v r j k h c x')

def falling(a,n): return S.prod(a-i for i in range(n))

def exp3(p):
    A,B,C=p
    return [1,A,B+A**2/2,C+A*B+A**3/6]

def expansion_B():
    # v! (2/k)^v B(v,k), coefficient of k^-p
    idx=S.symbols('idx',integer=True)
    coeff=[0]*4
    for i in range(4):
        # Factors (1+(v+2-2i-2t)/k), 0<=t<v-2i and (1+t/k), 1<=t<=i.
        logc=[(-1)**(d-1)*(S.summation((v+2-2*i-2*idx)**d,(idx,0,v-2*i-1))+
            sum(t**d for t in range(1,i+1)))/S.Integer(d) for d in (1,2,3)]
        for d,w in enumerate(exp3(logc)[:4-i]):
            coeff[i+d]+=w*4**i*falling(v,2*i)/factorial(i)
    _,a,b,d=map(S.factor,coeff)
    return [a,S.factor(b-a*a/2),S.factor(d-a*b+a**3/3)]

def gap_logs(terms):
    def shifted(s):
        u=r-3*s
        a,b,c=[t.subs(v,u) for t in terms]
        return [u*s+a,-u*s**2/2-s*a+b,u*s**3/3+s**2*a-2*s*b+c]
    m,p,q=shifted(-j),shifted(j),shifted(S.Integer(0))
    return [S.factor(a+b-2*t) for a,b,t in zip(m,p,q)]

def check_polynomial(r0,j0,cc):
    # direct evaluation at a 2r+1 point grid and exact backward substitution
    def B(t,l):
        return sum(comb((t+l+2)//2-i,t-2*i)*comb(l+i,i) for i in range(t//2+1))
    d=2*r0
    start=j0+(r0-j0)%2
    grid=[start+2*i for i in range(d+1)]
    def high(vals):
        out=[]
        for i in range(4):
            z=vals[:d-i+1]
            for _ in range(d-i): z=[b-a for a,b in zip(z,z[1:])]
            top=F(z[0],factorial(d-i)*2**(d-i))
            out.append(top)
            vals=[w-top*k0**(d-i) for k0,w in zip(grid,vals)]
        return out
    a=high([B(r0+3*j0,z-j0)*B(r0-3*j0,z+j0) for z in grid])
    b=high([B(r0,z)**2 for z in grid])
    limit=F(factorial(r0)**2,factorial(r0+3*j0)*factorial(r0-3*j0))
    assert a[0]==limit*b[0]
    g=[F(str(S.cancel(S.sympify(t).subs({r:r0,j:j0})))) for t in cc]
    for i in range(4):
        assert a[i]==limit*sum(b[i-m]*g[m] for m in range(i+1)),(r0,j0,i)
if __name__=='__main__':
    t=expansion_B()
    print('log B',t)
    p=gap_logs(t)
    print('log Q',p)
    cc=list(map(S.factor,exp3(p)))
    print('Q',cc)
    a,b,d=cc[1:]
    print('h series',a/2,S.factor((b-a*c)/4),S.factor((d-2*b*c+a*c*c)/8))
    n=0
    for r0 in range(3,25):
        for j0 in range(1,1+r0//3):
            check_polynomial(r0,j0,cc);n+=1
    print(n,'exact checks OK')
