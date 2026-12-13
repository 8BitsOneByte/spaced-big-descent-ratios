"""Small-slack polynomial checks for the first correction of the growth factor."""
from full_rays import P,X,fmpz
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import monotonic
from hashlib import sha256
import csv,sys
a=1+30*X
s=a*a-5*X**2
M=s+8*X*a
Q=s*a
p=X*M
H=p+3*Q
N=25*X**3-25*X**2*a+15*X*a*a+a**3
f=125*X**5-375*X**4*a+200*X**3*a**2-10*X**2*a**3-45*X*a**4-7*a**5
g=-32*X**2*(5*X-3*a)*f
d=s*N**2
W=(a+X)**3*(a-X)
V=s*s
def values(r,shift):
    # 2^r r! p^r B(r,r Q/p+shift)
    k=r*Q+shift*p
    m=r//2
    wt=[fmpz(1)]
    for i in range(m):
        wt.append(wt[-1]*(r-2*i)*(r-2*i-1)//(i+1))
    def split(i,t):
        if i==t:return P([1]),P([1]),P([wt[i]])
        j=(i+t)//2
        a1,b1,c1=split(i,j)
        a2,b2,c2=split(j+1,t)
        aa=a1*4*p*(k+(j+1)*p)
        bb=b2*(k+(r+2-2*j)*p)*(k+(4-r+2*j)*p)
        return aa*a2,b1*bb,c1*bb+c2*aa
    b=split(0,m)[2]
    return b if r%2==0 else b*(k+3*p)
def polys(r):
    b=values(r,0)
    c=values(r,2)
    x=r*H
    L=x*x*d*(c*V-b*W)-x*p*b*W*g
    U=p*p*b*W*d
    return L,U
def check(r):
    L,U=polys(r)
    assert not L[0] and not L[1]
    assert not U[0] and not U[1]
    a=L.coeffs();b=U.coeffs()
    assert len(b)==3*r+19 and len(a)<=len(b),(r,len(a),len(b))
    limit=0;dig=sha256()
    for i in range(2,len(b)):
        z=abs(a[i]) if i<len(a) else 0
        assert b[i]>0 and z<20*b[i],(r,i)
        limit=max(limit,int(z//b[i])+1)
        dig.update(bytes([int(z%251),int(b[i]%251)]))
    return r,len(b)-2,limit,dig.hexdigest()
def run(lo,hi,n,file):
    start=monotonic()
    if not __debug__:raise RuntimeError
    with Path(file).open('x',encoding='ascii',newline='') as f,ProcessPoolExecutor(n) as pool:
        w=csv.writer(f)
        w.writerow(['r','coefficient_pairs','strict_upper_bound','checksum'])
        for row in pool.map(check,range(lo,hi+1)):
            w.writerow(row)
            if row[0]%50==0 or row[0]==hi:
                f.flush()
                print(*row[:3],round(monotonic()-start,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:4]),sys.argv[4])
