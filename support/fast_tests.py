"""Check distant examples and compare a complete row with the word recurrence."""
from fast_peak import certify,step
from location import seeds
from csv import DictReader
from peak import count
from time import monotonic
from math import floor
import json

def exact(r,j,k):
    def ratio(t):
        return count(r-3*j,t+j)*count(r+3*j,t-j),count(r,t)**2
    a,b=ratio(k-2)
    c,d=ratio(k)
    e,f=ratio(k+2)
    return a*d<b*c and e*d<f*c

def short():
    for r,j,k in [(40917,1,111059),(131437,99,356739),(181047,32,491387)]:
        q=certify(r,j)
        assert q['certified'] and q['column']==k
        print(json.dumps(q),flush=True)
    try:step(40917,1,111058)
    except ValueError:pass
    else:raise ArithmeticError('Invalid parity accepted')
    a=10**50
    for j in (1,10**25,10**50):
        p=certify(3*a+2,j)
        assert p['certified'] and p['length']%3==2
        print(json.dumps(p),flush=True)

def row(r=25001):
    start=monotonic()
    t=seeds()
    sig=0
    hard=[]
    vals=[]
    for j in range(1,r//3+1):
        d=98304*j/r
        i=min(32767,int(d))
        a,b=t[i]+(d-i)*(t[i+1]-t[i])
        k=2*floor((r*a+b+2-r%2)/2)+r%2
        v=certify(r,j,k)
        if not v['certified']:
            hard.append(j)
            col=next(c for c in [k,k-2,k+2] if exact(r,j,c))
            n=(3*col+r+2)//2
        else:n=v['length']
        sig^=(n+1000003*j)*(j+199999)*(j+987654321)
        vals.append(n)
    with open('jumps-25002.csv',encoding='ascii') as stream:
        check=next(x for x in DictReader(stream) if int(x['r'])==r)
        assert int(check['checksum64'])==sig%2**64
    with open('tilts-25002-tilts.csv',encoding='ascii') as stream:
        check=next(x for x in DictReader(stream) if int(x['r'])==r)
        for m in range(1,6):
            assert max(n+3*m*j for j,n in enumerate(vals,1))==int(check['m'+str(m)])
    print('Matched row',r,'peaks',len(vals),'exact fallbacks',hard,'seconds',round(monotonic()-start,2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    short()
    row()
