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
    audit(peaks,limit,path,t)
def audit(peaks,limit,path,t):
    worst=(0,1,0,0)
    with open(path+'-hull.csv','x',encoding='ascii',newline='') as f:
        w=csv.writer(f)
        w.writerow(['r','gaps','vertices','numerator','denominator','index'])
        for r in range(3,limit+1):
            a=r//3
            seq=peaks[r,:a+1].tolist()
            stack=[]
            for j in range(1,a+1):
                while len(stack)>1:
                    i=stack[-2]
                    h=stack[-1]
                    if (seq[h]-seq[i])*(j-i)>(seq[j]-seq[i])*(h-i):break
                    stack.pop()
                stack.append(j)
            num,den,pos=0,1,1
            for i,j in zip(stack,stack[1:]):
                d=j-i
                for h in range(i+1,j):
                    n=(seq[i]-seq[h])*d+(seq[j]-seq[i])*(h-i)
                    if not 0<=n<3*d:raise ArithmeticError(('hull',r,i,h,j,n,d,seq[i:j+1]))
                    if n*den>num*3*d:num,den,pos=n,3*d,h
            if num*worst[1]>den*worst[0]:worst=num,den,r,pos
            w.writerow([r,a,len(stack),num,den,pos])
            if r%2500==0:print(r,worst,round(time.monotonic()-t,2),flush=True)
    print('All hulls passed',worst,'time',time.monotonic()-t)
if __name__=='__main__':
    if len(sys.argv)==3:
        peaks=np.load(sys.argv[1],allow_pickle=False)
        audit(peaks,len(peaks)-1,sys.argv[2],time.monotonic())
    else:run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4])
