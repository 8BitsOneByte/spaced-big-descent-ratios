"""Exact normalized saddle coefficients of weighted concavity."""
from pathlib import Path
import sys
from flint import fmpq_poly as P, fmpq as Q, fmpz_poly, arb, ctx
from math import factorial,prod
from time import monotonic
u=P([0,1]);one=P([1]);s=1-5*u*u;L0=s*s+16*u;L=(1-u*u)*L0
M=s+8*u; Z=s+u*M; E=Z**2*L0**2; du=u*(1-u*u)

def deriv(p,k):
    return du*(s*p.derivative()-k*s.derivative()*p)
def coefficients(N,height=False):
    H=[one];a=u*L
    for i in range(1,2*N+1):
        a=deriv(a,i+1)
        q,rem=divmod(a,du)
        assert not rem
        H.append(2*q*L0**(i-1)/factorial(i+2))
    # local coordinate s*L0 : effective Gaussian inverse size is y/E
    def power(alpha,n):
        row=[one]
        for i in range(1,n+1):
            row.append(sum((H[j]*row[i-j]*((alpha+1)*j-i) for j in range(1,i+1)),P())/i)
        return row
    h=[power(Q(-2*i-1,2),2*i) for i in range(N+1)]
    def integral(l,j):
        a=[one]
        z=(1+(l if height else 2*l)+j)*u*M+(2*u-u*u+3*j-(l if height else 0))*s
        for i in range(1,2*N+1):
            a.append((deriv(a[-1],i-1)+z*a[-1])/i)
        a=[v*L0**i for i,v in enumerate(a)]
        return [(-1)**i*prod(range(1,2*i,2))*sum((h[i][k]*a[2*i-k] for k in range(2*i+1)),P())
            for i in range(N+1)]
    return [[integral(l,j) for j in (-1,0,1)] for l in range(2 if height else 3)]

def conv(a,b,N):
    return [sum((a[k]*b[i-k] for k in range(i+1)),P()) for i in range(N+1)]

def weight(X,c,N):
    mu=6
    A=Z**2*(Z+2*s)
    B=2*(1+c)*s*u*L*E
    W=[A*A,2*A*B,B*B]
    numer=[conv(row[0],row[2],N) for row in X]
    den=[conv(row[1],row[1],N) for row in X]
    def val(l):
        return conv(numer[l],conv(den[(l+1)%3],den[(l+2)%3],N),N)
    a,b,d=map(val,(0,1,2))
    def mult(W,t):
        return [sum((W[k]*t[i-k] for k in range(min(i,2)+1)),P()) for i in range(N+1)]
    g=mult(W,[q-p for p,q in zip(a,b)])
    B+=mu*s*u*L*E
    h=mult([A*A,2*A*B,B*B],[p-q for p,q in zip(b,d)])
    C=[p+q for p,q in zip(g,h)]
    assert all(not p for p in C[:3])
    return C
if __name__=='__main__':
    when=monotonic()
    N=int(sys.argv[1])
    X=coefficients(N)
    C=weight(X,2,N)
    print('computed',monotonic()-when)
    for i,p in enumerate(C):
        if not p:continue
        print(i,p.degree(),next(j for j in range(p.degree()+1) if p[j]),p[3],float(p(Q(1,5))/Z(Q(1,5))**6/E(Q(1,5))**i*125)/1000**(i-3))
    print('leading coeff',C[3].factor())
