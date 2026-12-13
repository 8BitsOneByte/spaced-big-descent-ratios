"""Weighted concavity sufficient for a single rise/fall transition at EVERY gap."""
from full_rays import P,X,summands
def step(a,b,N):
    c,d=a(X+1),b(X+1)
    T=(c*b-a*d)*(N**2)
    return T*d(X+1)-T(X+1)*b
def ray(r,c):
    k=2-r%2
    a=summands(r+3,k-1)*summands(r-3,k+1)
    b=summands(r,k)**2
    return step(a,b,3*X+(3*k+r+2)//2+c)

def prodlinear(top,bot):
    if top==bot:return X+top
    m=(top+bot)//2
    return prodlinear(top,m+1)*prodlinear(m,bot)
def column(k,n):
    from math import comb
    if k==0:return P([2])
    a=(k+3)//2
    m=k+2-a
    weights=[comb(j,k+2-j) for j in range(a,k+3)]
    def tree(i,t):
        if i==t:return P([1]),P([1]),P([weights[i]])
        h=(i+t)//2
        p,q,r=tree(i,h)
        d,e,f=tree(h+1,t)
        px=p*(X+n-a-h-k)
        ey=e*(X+n-a-h)
        return px*d,q*ey,r*ey+px*f
    s=tree(0,m)[2]
    if k>m:s*=prodlinear(n-a-m,n-a-k+1)
    return s
def along_col(k,n,c):
    def pair(d):
        x=k+2*d
        v=[column(x+j,n+3*d) for j in (-1,0,1)]
        return x*v[0]*v[2],(x+1)*(v[1]**2)
    a,b=pair(0)
    p,q=pair(1)
    e,f=pair(2)
    t=X+n+c
    return (p*b-a*q)*(t**2)*f-(e*q-p*f)*((t+3)**2)*b
