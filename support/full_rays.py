"""Prove strict unimodality for a triangular range of (r,j), with NO bound on k."""
import sys, time, csv
from pathlib import Path
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from flint import fmpz_poly as P, fmpz
from math import comb
X=P([0,1])

def summands(v,k):
    """v! B(v,k+2X) -- binary splitting for the hypergeometric sum."""
    m=v//2
    p=(v+k+2)//2
    wt=[fmpz(1)]
    for i in range(m):
        wt.append(wt[-1]*(v-2*i)*(v-2*i-1)//(i+1))
    def tree(i,t):
        if i==t:return P([1]),P([1]),P([wt[i]])
        h=(i+t)//2
        a,b,c=tree(i,h)
        d,e,f=tree(h+1,t)
        ax=a*(2*X+(k+h+1))
        ey=e*(X+(p-h))*(X+(p-v+h+1))
        return ax*d,b*ey,c*ey+ax*f
    y=tree(0,m)[2]
    return y if v%2==0 else y*(X+p-m)

@lru_cache(96)
def side(v,k):
    p=summands(v,k)
    return p,p(X+1)
def pair(r,j,k):
    a,b=side(r+3*j,k-j)
    c,d=side(r-3*j,k+j)
    e,f=side(r,k)
    return a*c,e*e,b*d,f*f

def sign_change(p):
    c=p.coeffs()
    first=next((i for i,u in enumerate(c) if u>0),len(c))
    if first==0 or first==len(c) or min(c[first:])<0 or c[0]>=0:return -1
    return first

def check(r,j):
    k=j+(r-j)%2
    a,b,c,d=pair(r,j,k)
    p=a*d-b*c
    if p.degree()!=4*r-2 or p[4*r-2]<=0: raise ArithmeticError(('degree',r,j))
    cut=sign_change(p)
    if cut<0: raise ArithmeticError(('pattern',r,j))
    lo,hi=0,2*r
    assert p(lo)<0<p(hi)
    while hi-lo>1:
        m=(lo+hi)//2
        if p(m)<0:lo=m
        else:hi=m
    if not (p(lo)<0<p(hi)):raise ArithmeticError(('tie',r,j,hi))
    return r,j,k,cut,k+2*hi,(3*(k+2*hi)+r+2)//2

def part(r):
    return [check(r,j) for j in range(1,r//3+1)]
def run(lo,hi,path,workers):
    t=time.monotonic()
    with Path(path).open('x',newline='',encoding='ascii') as f,ProcessPoolExecutor(workers) as pool:
        c=csv.writer(f)
        c.writerow(['r','gap','first_k','cut','peak_k','peak_n'])
        cnt=0
        for r,rays in zip(range(lo,hi+1),pool.map(part,range(lo,hi+1))):
            c.writerows(rays)
            cnt+=len(rays)
            if r%10==0 or r==hi:
                f.flush()
                print(r,cnt,round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],int(sys.argv[4]))
