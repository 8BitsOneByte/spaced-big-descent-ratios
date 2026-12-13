"""Dyadic peak brackets. The seeds affect runtime and search success only."""
import ctypes as ct
import numpy as np
from location import seeds
from pathlib import Path
import time,sys,csv

def run(R,limit,path,libpath):
    if not (3<=R<=150000 and 3<=limit<=min(30000,R)):raise ValueError
    t=time.monotonic()
    lib=ct.CDLL(str(Path(libpath).resolve()))
    fun=lib.step
    fun.argtypes=[ct.c_int]*4+[ct.c_void_p]*7+[ct.c_int,ct.c_void_p]
    s=np.ascontiguousarray(seeds(),np.float64)
    if not (s.shape==(32769,2) and np.isfinite(s).all() and abs(s).max()<4):raise ValueError
    print('seeds',s[0],s[-1],flush=True)
    end=5*R+60
    size=2*end//3+10
    mem=np.zeros(size*25*4,np.uint64)
    if mem.ctypes.data%16:raise ValueError('alignment')
    next_r,due,tot=[np.zeros(R+1,np.int32) for i in range(3)]
    digest=np.zeros(R+1,np.uint64)
    peaks=np.zeros((limit+1,limit//3+1),np.int32)
    err=np.zeros(6,np.int32)
    err[3]=119
    args=[a.ctypes.data for a in [mem,next_r,due,s,tot,digest,peaks]]
    low=1
    while low<=end:
        hi=min(low+3999,end)
        rc=fun(low,hi,R,size,*args,limit,err.ctypes.data)
        print(hi,sum(map(int,tot)),rc,err.tolist(),round(time.monotonic()-t,2),flush=True)
        if rc:raise ArithmeticError(rc,err.tolist())
        low=hi+1
    if not np.array_equal(tot,np.arange(R+1)//3):raise ArithmeticError('coverage')
    for name in ['rays-003-060.csv','rays-061-450.csv']:
        with open(name,encoding='ascii') as f:
            for row in csv.DictReader(f):
                r,j,n=map(int,[row['r'],row['gap'],row['peak_n']])
                if r<=limit and peaks[r,j]!=n:raise ArithmeticError((r,j,n))
    print('overlap checks passed through',min(limit,450))
    with open(path+'.csv','x',encoding='ascii',newline='') as f:
        w=csv.writer(f)
        w.writerow(['r','brackets','checksum64'])
        w.writerows((r,tot[r],int(digest[r])) for r in range(3,R+1))
    changes={}
    diagonal={}
    ties=[]
    for r in range(3,limit-2):
        d=peaks[r+3,1:r//3+1]-peaks[r,1:r//3+1]
        if r==4:
            if d[0]!=9:raise ArithmeticError('initial')
        elif d.min()<12 or d.max()>27:raise ArithmeticError((r,d.min(),d.max()))
        for v,f in zip(*np.unique(d,return_counts=True)):
            changes[int(v)]=changes.get(int(v),0)+int(f)
        a=r//3
        v=int(peaks[r+3,a+1]-peaks[r,a])
        if v not in (9,12):raise ArithmeticError((r,a,v))
        diagonal[v]=diagonal.get(v,0)+1
    print('Distance jumps',changes,'diagonal',diagonal,flush=True)
    profile=[]
    for r in range(3,limit+1):
        d=np.diff(peaks[r,1:r//3+1])
        if len(d) and (d.max()>0 or d.min()<-18):raise ArithmeticError(('later peak',r,int(d.argmax()+1)))
        profile.append((r,r//3-1,int(np.count_nonzero(d)),int(-d.min(initial=0))))
    print('All gap comparisons passed',sum(v[1] for v in profile),'largest drop',max(v[3] for v in profile),flush=True)
    with open(path+'-order.csv','x',encoding='ascii',newline='') as f:
        w=csv.writer(f);w.writerow(['r','comparisons','drops','largest_drop'])
        w.writerows(profile)
if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4])
