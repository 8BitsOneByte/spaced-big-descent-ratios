"""Strict comparison Q(r+1,k+1)>Q(r,k) on both thin strips."""
from concavity import column,summands
from pathlib import Path
from time import perf_counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import csv,sys

def pol(mode,i,threshold):
    if mode=='r':
        k=2-i%2
        def A(l):
            return [summands(i+l-3*j,k+l+j) for j in [-1,0,1]]
        a,b,c=A(0)
        d,e,f=A(1)
        # factorial prefactors in Q: (r!)^2 / [(r+3)!(r-3)!]
        # L_(r+1)/L_r=(r+1)^2/[(r+4)(r-2)]
        return (i+1)**2*d*f*b*b-(i+4)*(i-2)*a*c*e*e
    n=(3*i+threshold+3)//2
    def A(l):
        return [column(i+l+j,n+2*l) for j in [-1,0,1]]
    a,b,c=A(0)
    d,e,f=A(1)
    return (i+1)**2*d*f*b*b-i*(i+2)*a*c*e*e

def verify(params):
    mode,i,threshold=params
    t=perf_counter()
    p=pol(mode,i,threshold)
    v=p.coeffs()
    if len(v)!=4*i+3 or min(v)<=0:
        raise ArithmeticError((mode,i,len(v),[j for j,f in enumerate(v) if f<=0][:10]))
    digest=sha256()
    for m in v:
        b=int(m).to_bytes((int(m).bit_length()+7)//8,'big')
        digest.update(len(b).to_bytes(4,'big')+b)
    return mode,i,len(v),digest.hexdigest(),round(perf_counter()-t,3)

def run(lo,hi,threshold,workers,path):
    start=perf_counter()
    todo=[(mode,i,threshold) for i in range(lo,hi+1) for mode in ('r','k') if i>=3 or mode=='k']
    with Path(path).open('x',newline='',encoding='ascii') as f,ProcessPoolExecutor(workers) as ex:
        w=csv.writer(f)
        w.writerow(['mode','index','positive_coefficients','sha256','secs'])
        for t,v in enumerate(ex.map(verify,todo)):
            w.writerow(v)
            if (t+1)%50==0 or t+1==len(todo):
                f.flush()
                print(t+1,v[1],round(perf_counter()-start,1),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:5]),sys.argv[5])
