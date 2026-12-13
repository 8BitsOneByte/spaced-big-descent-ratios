"""Probe exact rays by a recurrence for the generating function in n and k."""
from math import comb, factorial
from time import perf_counter
import sys
from pathlib import Path
from flint import fmpz as Z

def B(r,k):
    assert r>=0 and k>=0 and (r+k)%2==0
    return sum(comb((r+k+2)//2-i,r-2*i)*comb(k+i,i) for i in range(r//2+1))
