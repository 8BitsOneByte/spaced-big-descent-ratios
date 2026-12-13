"""Verify coverage and cross-run agreement of the stored certificate tables.
This is a manifest check. Regenerate the tables for the full computation.
"""
from pathlib import Path
from csv import DictReader
import numpy as np

def check_brackets(name,limit):
    data=[]
    with open(name,encoding="ascii") as stream:
        for r,row in enumerate(DictReader(stream),3):
            assert int(row['r'])==r and int(row['brackets'])==r//3
            sig=int(row['checksum64'])
            assert 0<=sig<2**64
            data.append(sig)
    assert len(data)==limit-2
    print(name,'rays',sum(i//3 for i in range(3,limit+1)))
    return data

def run():
    if not __debug__:raise RuntimeError('Enable assertions')
    rows=np.load('figures-3000.npy',allow_pickle=False)
    assert rows.shape==(3001,1001)
    base=check_brackets('jumps-25002.csv',25002)
    for name,n in [('tilts-25002.csv',25002),('order-25000.csv',25000),('figures-3000.csv',3000)]:
        assert base[:n-2]==check_brackets(name,n)
    if Path('brackets-100000.csv').is_file():
        assert check_brackets('brackets-100000.csv',100000)[:len(base)]==base
    else:raise FileNotFoundError('brackets-100000.csv')
    assert base==check_brackets('hull-25002.csv',25002)
    with open('hull-25002-hull.csv',encoding='ascii') as f:
        hulls=list(DictReader(f))
    assert len(hulls)==25000
    for r,line in enumerate(hulls,3):
        a=r//3
        assert int(line['r'])==r and int(line['gaps'])==a and 1<=int(line['vertices'])<=a
        assert 0<=int(line['numerator'])<int(line['denominator']) and 1<=int(line['index'])<=a
    print('Verified all hull manifest rows.')
    a=Path('jumps-25002-order.csv').read_text(encoding='ascii')
    b=Path('order-25000-order.csv').read_text(encoding='ascii')
    assert a.startswith(b)
    small=list(DictReader(open('small-growth.csv',encoding='ascii')))
    assert len(small)==1802
    for r,line in enumerate(small,1):
        assert int(line['r'])==r and int(line['coefficient_pairs'])==3*r+17
        assert 0<int(line['strict_upper_bound'])<=12 and len(bytes.fromhex(line['checksum']))==32
    assert sum(int(x['coefficient_pairs']) for x in small)==4904143
    print('Small slack coefficient pairs',4904143)
    changes=list(DictReader(a.splitlines()))
    tilts=list(DictReader(open('tilts-25002-tilts.csv',encoding='ascii')))
    assert len(tilts)==len(changes)==25000
    for r,(c,t) in enumerate(zip(changes,tilts),3):
        n=r//3
        assert int(c['r'])==int(t['r'])==r and int(c['comparisons'])==n-1
        assert int(c['largest_drop']) in range(0,19,3) and 0<=int(c['drops'])<=n-1
        assert int(t['gaps'])==n
        if r>3000:continue
        v=rows[r,1:n+1].astype(np.int64)
        assert np.all((2*v-2-r)%3==0) and np.all(v>0)
        change=v[:-1]-v[1:]
        assert np.all(change>=0)
        assert int(c['drops'])==np.count_nonzero(change)
        assert int(c['largest_drop'])==max(change,default=0)
        j=np.arange(1,n+1)
        h=[max(v+3*m*j) for m in range(7)]
        assert h[1:-1]==[int(t['m'+str(m)]) for m in range(1,6)]
        for m in range(6):
            assert np.count_nonzero(change>3*m)==n+(h[m]-h[m+1])//3
        sig=0
        for i,k in enumerate(v,1):
            sig^=(int(k)+1000003*i)*(i+199999)*(i+987654321)
        assert sig%(2**64)==base[r-3]
    print('All comparisons, checksum overlaps and small-row tilt counts passed.')
if __name__=='__main__':run()
