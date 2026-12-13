"""Cross-check exact ray data and both infinite-strip manifests against the defining sums."""
import csv,hashlib
from collections import Counter
from math import comb,factorial
from functools import lru_cache
from pathlib import Path
from fractions import Fraction
import sys
from probe import B
from concavity import column,ray,along_col
from full_rays import summands
from height import pol
def check(condition,what):
    if not condition: raise ArithmeticError(what)
def audit_files(names,mode):
    found=set()
    totals=Counter()
    for name in names:
        for item in csv.DictReader(Path(name).open(encoding='ascii')):
            m=item['mode']
            r=int(item['index'])
            check((m,r) not in found,(m,r))
            found.add((m,r))
            expected=4*r+3 if mode=='height' else 6*r+(-1 if m=='r' else 15)
            check(int(item['positive_coefficients'])==expected,item)
            check(len(bytes.fromhex(item['sha256']))==32,item)
            if mode!='height':
                check(int(item['n_min'])==((3*r+1802+3)//2 if m=='k' else 0),item)
            totals[m]+=expected
    check(found=={('r',r) for r in range(3,1803)}|{('k',k) for k in range(1,1803)},mode)
    print(mode,'rows',len(found),'coefficients',totals,'all',sum(totals.values()),flush=True)

def runs(n,l):
    return sum(comb(i,l+2-i)*comb(n-i,l) for i in range((l+3)//2,min(n,l+2)+1))
def direct(n,l):
    r=2*n-2-3*l
    return B(r,l) if r<3*l else runs(n,l)
def q(n,k):
    return Fraction(direct(n,k-1)*direct(n,k+1),direct(n,k)**2)
def diff(n,k):
    return q(n+3,k+2)-q(n,k)
def trials():
    for n in range(1,13):
        # Reconstruct the binary language literally, with overlaps.
        tot=Counter()
        for w in range(2**(n-1)):
            bits=format(w,'0'+str(n-1)+'b')+'1' if n>1 else '1'
            l=sum(bits.startswith(a,i) for i in range(n) for a in ('10','011'))
            tot[l]+=1
        check(set(tot)==set(range((2*n-2)//3+1)),n)
        for k,a in tot.items():
            r=2*n-2-3*k
            check(a==B(r,k)==runs(n,k),(n,k,a))
    try:B(5,4)
    except AssertionError:pass
    else:raise ArithmeticError('Parity mismatch accepted')
    check(B(3,1)==5 and B(0,2)==1,(B(3,1),B(0,2)))
    for r in (3,4,5,8,13,18,22,40,57,88,150,253):
        k=2-r%2
        for l in range(4):
            for i in (-1,0,1):
                v=r+l-3*i
                m=k+l+i
                a=summands(v,m)
                for j in (0,2,3*r):
                    check(int(a(j))==factorial(v)*runs((v+3*(m+2*j)+2)//2,m+2*j),('ray',v,m,j))
        for m in (r-3,r,r+3):
            n=(1805+3*m)//2
            a=column(m,n)
            for i in (0,2,500):
                check(int(a(i))==factorial(m)*runs(n+i,m),('col',r,m,i))
        for mode in ('k','r'):
            wt=ray(r,2) if mode=='r' else along_col(r,(3*r+1805)//2,2)
            he=pol(mode,r,1802)
            for j in (0,7,89):
                t=k+2*j if mode=='r' else r
                n=(3*t+r+2)//2 if mode=='r' else (3*t+1805)//2+j
                check((n+2)**2*diff(n,t)>(n+5)**2*diff(n+3,t+2) and wt(j)>0,(mode,r,'weight'))
                check(q(n+2,t+1)>q(n,t) and he(j)>0,(mode,r,'height'))
    print('Literal binary enumeration through 12, invalid parity and polynomial spot checks passed.')
def rays():
    seen=set()
    for name in ['rays-003-060.csv','rays-061-450.csv']:
        for row in csv.DictReader(Path(name).open(encoding='ascii')):
            r,j,c,f,k,n=[int(a) for a in row.values()]
            check(c==j+(r-j)%2 and 0<f<4*r and 2*n-2==3*k+r and k>c and (r-k)%2==0,row)
            check((r,j) not in seen,row)
            seen.add((r,j))
    check(seen=={(r,j) for r in range(3,451) for j in range(1,r//3+1)},len(seen))
    print('Polynomial ray manifest passed',len(seen))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    audit_files(['strips-1-30.csv','strips-31-1802.csv'],'weighted')
    audit_files(['height-1-100.csv','height-101-1802.csv'],'height')
    rays()
    trials()
