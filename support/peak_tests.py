"""Regression tests for the standalone calculator and the jump witnesses."""
from peak import peak,optimum,count
from math import comb
import csv

def run():
    if not __debug__:raise RuntimeError('Enable assertions')
    for v in range(110):
        for k in range(v%2,110,2):
            a=(v+k+2)//2
            assert count(v,k)==sum(comb(a-i,v-2*i)*comb(k+i,i) for i in range(v//2+1))
    for f,a,b in [(optimum,2,3),(optimum,1,0),(peak,7,3),(count,1,0)]:
        try:f(a,b)
        except ValueError:continue
        raise ArithmeticError('Invalid input accepted')
    ans=optimum(1,1,True)
    assert [ans[k] for k in ('lengths','numerator','denominator')]==[[26],'207235','722402']
    num=0
    for name in ('rays-003-060.csv','rays-061-450.csv'):
        with open(name,encoding='ascii') as f:
            for row in csv.DictReader(f):
                r,j=int(row['r']),int(row['gap'])
                if r>60 and (r+71*j)%127:continue
                assert peak(r,j)['lengths']==[int(row['peak_n'])]
                num+=1
    length=lambda a,j:optimum(a,j)['lengths'][0]
    first=[(6,1),(3,1),(2,1),(5,4),(12,11),(26,25),(85,84)]
    second=[(2,1),(2,2),(1,1),(8,8),(21,21),(62,62)]
    assert [length(a,j)-length(a,j+1) for a,j in first]==list(range(0,19,3))
    assert [length(a+1,j)-length(a,j) for a,j in second]==list(range(12,28,3))
    assert [length(a+1,a+1)-length(a,a) for a in (3,1)]==[9,12]
    print('All 6050 count checks and',num,'peak comparisons passed. All 15 jump witnesses passed.')
if __name__=='__main__':run()
