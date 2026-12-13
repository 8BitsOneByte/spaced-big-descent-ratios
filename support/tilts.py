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
    mset=range(1,6)
    totals=[0]*5
    with open(path+'-tilts.csv','x',encoding='ascii',newline='') as f:
        w=csv.writer(f)
        w.writerow(['r','gaps','m1','m2','m3','m4','m5'])
        for r in range(3,limit+1):
            a=r//3
            seq=peaks[r,1:a+1]
            changes=np.diff(seq)
            h=[]
            for m in mset:
                tilt=changes+3*m
                top=int(np.maximum(tilt,0).sum())+int(seq[0])+3*m
                if top!=int((seq+3*m*np.arange(1,a+1)).max()):
                    raise ArithmeticError(('valley',r,m))
                h.append(top)
                totals[m-1]+=a
            w.writerow([r,a,*h])
    print('All tilted profiles passed',totals,'time',time.monotonic()-t)
if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4])
