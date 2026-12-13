"""Directed bounds for threshold curvature versus lattice rounding errors."""
from jump_check import *
from curvature import gpp
from location import seeds
def test(a,b,L,U):
    x=A(L).union(A(U))
    q=A(a).union(A(b))
    d=A(0)
    table=[]
    for t,w in [(-1,1),(0,-2),(1,1)]:
        l=L*min(1+t*a,1+t*b)
        h=U*max(1+t*a,1+t*b)
        v=A(l).union(A(h))
        p,gl=range_data(l,h)
        c=A('0.01') if l>=Q(15,1000) else A('0.1')
        pp=gpp(uof(l)).union(gpp(uof(h)))+A(0,c)
        d+=w*((1+t*q)*p+(unit*gl+small)/x)
        table.append((v,p,pp,t,w))
    if not d>A('.01'):return None
    yp=(table[2][1]-table[0][1])/(d*x)
    num=A(0)
    for v,p,pp,t,w in table:
        b1=t-v*yp
        num+=w*(pp*b1*b1-2*A(0,'.0005')*yp*b1+A(0,5000*R**2)*yp**2)
    if not num<0:return None
    loss=1 if L*(1-b)>=Q(15,1000) else (10 if L*(1-b)>Q(1802,D) else 22)
    # The first case has error far smaller than 0.001 z^2.
    alpha=A('.001') if loss==1 else A(loss)
    cost=9*(-num/d)*d.lower()/(4*alpha)
    if not cost>A('1.1'):return None
    return loss,float(d.lower()),float((-num/d).lower()),float(cost.lower())

def run():
    start=monotonic()
    assert H(Q(114,1000),Q(2,5))>A('.00001')
    w=seeds()
    def rough(q):return Q(round(1e7/(1+3*w[round(float(q)*32768),0])),10**7)
    stats={1:[],10:[],22:[]}
    todo=[(Q(i,100),Q(i+1,100),0) for i in range(39,100)]
    while todo:
        p,r,depth=todo.pop()
        a,b=p-Q(12,100000),min(Q(1),r+Q(12,100000))
        for j in [1,2,4,8,16,32,64,128]:
            L,U=rough(a)-Q(j,100000),rough(b)+Q(j,100000)
            if H(L,a)<A('-.00001') and H(U,b)>A('.00001'):break
        else:raise ArithmeticError((a,b))
        assert Q(1,10)<L<U<Q(16,100)
        v=test(a,b,L,U)
        if v is not None:stats[v[0]].append((depth,j,*v[1:]))
        else:
            assert depth<14,(float(a),float(b),float(L),float(U))
            h=(p+r)/2
            todo.extend([(p,h,depth+1),(h,r,depth+1)])
    for label,rows in stats.items():
        if rows:
            a,b,c,d,e=zip(*rows)
            print('Class',label,len(rows),'depth',max(a),'pad',max(b),'lower bounds',min(c),min(d),min(e))
    print('All intervals passed',sum(map(len,stats.values())),round(monotonic()-start,2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    run()
