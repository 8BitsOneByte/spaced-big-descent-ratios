from weight_check import *
if not __debug__:raise RuntimeError('Enable assertions')
N=18
X=coefficients(N,True)
a,b=X
def cross(a,b):
    return conv(conv(a[0],a[2],N),conv(b[1],b[1],N),N)
d=[x-y for x,y in zip(cross(b,a),cross(a,b))]
assert not d[0] and not d[1]
print('Leading',d[2].factor())
todo=[(Q(0),Q(56,125),0)]
checks=[]
while todo:
    l,h,n=todo.pop()
    e,f=bound(E,l,h)
    if e>0:
        low=bound(d[2],l,h)[0]/f**2
        if low>Q(1,10):
            rem=sum(norm(d[i],l,h)/(e**i*1000**(i-2)) for i in range(3,19))
            if low-rem>Q(1,10):
                high=max(sum(norm(ti,l,h)*(Q(1,50)/e)**i for i,ti in enumerate(v)) for row in X for v in row)
                if high<2:
                    checks.append((float(low-rem),float(high),n))
                    continue
    assert n<17,(l,h,n)
    m=(l+h)/2
    todo+= [(l,m,n+1),(m,h,n+1)]
print('Certified intervals',len(checks),'min margin',min(v[0] for v in checks),
      'max amp norm',max(v[1] for v in checks),'max depth',max(v[2] for v in checks))
assert 2*(Q(16,20**19)+8*Q(11,10)**3*Q(200000*10**33,1000**19))*1000**2<Q(1,100)
print('Height check OK')
