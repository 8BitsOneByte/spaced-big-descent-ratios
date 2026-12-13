"""Proof of the two finite-width strips for weighted concavity."""
from pathlib import Path
from time import perf_counter
from concurrent.futures import ProcessPoolExecutor,as_completed
from hashlib import sha256
from concavity import ray,along_col
import csv,sys

def verify(params):
    mode,i,threshold,c=params
    t=perf_counter()
    n0=(3*i+threshold+3)//2
    poly=ray(i,c) if mode=='r' else along_col(i,n0,c)
    v=poly.coeffs()
    if len(v)!=(6*i-1 if mode=='r' else 6*i+15) or min(v)<=0:
        raise ArithmeticError((mode,i,len(v),[j for j,f in enumerate(v) if f<=0][:8]))
    # Hash all verified coefficients, including their lengths.
    digest=sha256()
    for p in v:
        b=int(p).to_bytes((int(p).bit_length()+7)//8,'big')
        digest.update(len(b).to_bytes(4,'big')+b)
    return mode,i,n0 if mode=='k' else 0,len(v),digest.hexdigest(),round(perf_counter()-t,3)

def run(lo,hi,threshold,workers,path):
    start=perf_counter()
    todo=[(mode,i,threshold,2) for i in range(lo,hi+1) for mode in ('r','k') if i>=3 or mode=='k']
    with Path(path).open('x',newline='',encoding='ascii') as f,ProcessPoolExecutor(workers) as ex:
        w=csv.writer(f)
        w.writerow(['mode','index','n_min','positive_coefficients','sha256','secs'])
        for t,v in enumerate(ex.map(verify,todo)):
            w.writerow(v)
            if (t+1)%20==0 or t+1==len(todo):
                f.flush()
                print(t+1,v[1],round(perf_counter()-start,1),flush=True)
if __name__=='__main__':
    run(*map(int,sys.argv[1:5]),sys.argv[5])
