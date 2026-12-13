"""Exact optimal lengths for equally spaced big-descent ratios. Standard library only."""
import argparse
import json
from decimal import Decimal,localcontext
from functools import lru_cache
from math import comb,gcd

def count(v,k):
    """B(v,k) via a binary split of the positive part of the binomial sum."""
    if v<0 or k<0 or (v+k)%2: raise ValueError('Invalid slack, column or parity')
    a=(v+k+2)//2
    first=max(0,v-a)
    stop=v//2+1
    def block(lo,hi):
        # top/bot is the product of the forward ratios in the block.
        # total/bot is the sum of its terms relative to its first term.
        if hi-lo<=14:
            top,bot,total=1,1,0
            for i in range(lo,hi):
                den=(a-i)*(a-v+i+1)*(i+1)
                total=(total+top)*den
                top*=(v-2*i)*(v-2*i-1)*(k+i+1)
                bot*=den
            return top,bot,total
        mid=(lo+hi)//2
        A,B,C=block(lo,mid)
        D,E,F=block(mid,hi)
        return A*D,B*E,C*E+F*A
    top,bot,total=block(first,stop)
    initial=comb(a-first,v-2*first)*comb(k+first,first)
    result,left=divmod(initial*total,bot)
    if top!=0 or left!=0 or result<=0:raise ArithmeticError('Coefficient check failed')
    return result

def peak(r,j,exact=False):
    """Return all maximizing columns and lengths at fixed r, with local witnesses."""
    if j<1 or r<3*j:raise ValueError('The gap must be positive and 3*gap <= slack')
    c=j+(r-j)%2
    @lru_cache(8)
    def ratio(h):
        k=c+2*h
        return count(r+3*j,k-j)*count(r-3*j,k+j),count(r,k)**2
    def step(h):
        a,b=ratio(h)
        d,e=ratio(h+1)
        return d*b-a*e
    def sign(x):return (x>0)-(x<0)
    lo,hi=0,1
    if step(0)<=0:raise ArithmeticError('First step failed')
    while step(hi)>0:
        lo,hi=hi,hi*2
    while hi-lo>1:
        h=(lo+hi)//2
        if step(h)>0:lo=h
        else:hi=h
    hmax=hi+int(step(hi)==0)
    differences=[step(h) for h in range(hi-1,hmax+1)]
    signs=[sign(d) for d in differences]
    if signs not in ([1,-1],[1,0,-1]):raise ArithmeticError('Peak bracket failed')
    cols=[c+2*h for h in range(hi,hmax+1)]
    a,b=ratio(hi)
    with localcontext() as context:
        context.prec=18
        approx=str(Decimal(a)/Decimal(b))
    result={'slack':r,'gap':j,'columns':cols,'lengths':[(3*k+r+2)//2 for k in cols],
        'value_rounded':approx,'first_comparison_column':cols[0]-2,'step_signs':signs,
        'cross_differences_mod_1000000007':[d%1000000007 for d in differences]}
    if exact:
        g=gcd(a,b)
        result.update({'numerator':str(Decimal(a//g)),'denominator':str(Decimal(b//g))})
    return result

def optimum(distance,gap,exact=False):
    if not 1<=gap<=distance: raise ValueError('Require 1 <= gap <= distance')
    return {'distance':distance,**peak(3*distance+2,gap,exact)}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--distance',type=int,help='Distance of the central column from the right endpoint')
    group.add_argument('--slack',type=int,help='Analyze one ray, with slack 2*n-2-3*k')
    parser.add_argument('--gap',type=int,required=True)
    parser.add_argument('--exact',action='store_true',help='Include the full reduced rational value')
    args=parser.parse_args()
    try:
        ans=peak(args.slack,args.gap,args.exact) if args.distance is None else optimum(args.distance,args.gap,args.exact)
        print(json.dumps(ans,indent=2))
    except ValueError as ex: parser.error(str(ex))
if __name__=='__main__':main()
