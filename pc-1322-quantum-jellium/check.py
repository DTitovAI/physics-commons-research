"""Finite exact model of the replication coefficient. No continuum claim."""
from fractions import Fraction as F
from itertools import product
from math import comb

def trial(cells):
    # Two sites per cell. One common random variable correlates all sites.
    length=2*cells
    def energy(pattern, active):
        positions=[2*i+(bit ^ active[i]) for i,bit in enumerate(pattern)]
        pairs=sum(F(1,min(x-y,length-x+y)) for i,x in enumerate(positions) for y in positions[:i])
        local=sum(F((i+1)*(x%2),3*i+2) for i,x in enumerate(positions))
        return local+pairs
    scenarios=[(F(2,5),tuple(0 for i in range(cells))),
               (F(3,5),tuple((i*i+2*i+1)%3==0 for i in range(cells)))]
    def value(flags):
        return sum(w*energy(pattern,flags) for w,pattern in scenarios)
    off=value((0,)*cells)
    on=value((1,)*cells)
    # Sum of costs of individual activations in the unchanged medium.
    slope=sum(value(tuple(int(i==j) for i in range(cells)))-off for j in range(cells))
    # Compute all polynomial coefficients independently by enumerating subsets.
    coeff=[F(0)]*(cells+1)
    for flags in product((0,1),repeat=cells):
        e=value(flags)
        m=sum(flags)
        for k in range(m,cells+1):
            coeff[k]+=e*(-1)**(k-m)*comb(cells-m,k-m)
    assert coeff[:3]==[off,slope,on-off-slope] and not any(coeff[3:])
    assert coeff[2]!=0
    print(cells, 'cells,', 2**cells,'flag patterns, coefficients',*coeff[:3], 'higher all zero')

for n in (3,4,6,8,10):
    trial(n)
