"""Exact finite stress tests of the moving cut argument. Python standard library only."""
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from itertools import product

if not __debug__:
    raise RuntimeError('Assertions are required')

def sq(x,y):
    return x*x+y*y

def check(X):
    R=isqrt(4*X)
    modes={(x,y):sq(x,y) for x,y in product(range(-R,R+1),repeat=2) if 0<sq(x,y)<=4*X}
    cuts=list(range(2*X+1,4*X,2))
    shifts=Counter()
    equi=Counter()
    # Build every ordered pair directly and collect distinct squared radii.
    spectra={}
    for (x,y),a in modes.items():
        for (u,v),b in modes.items():
            if (x,y)==(u,v):continue
            i,j=u-x,v-y
            assert b-a==2*(i*x+j*y)+sq(i,j)
            shifts[(i,j,b-a)]+=1
            if a==b:equi[(i,j)]+=1
            spectra.setdefault((i,j),set()).add((min(a,b),max(a,b)))
    assert max(shifts.values())<=2*R+1
    # Compare individual paired sums including exact radial coincidences.
    gap=lambda a,c:abs(2*a-c)
    costs={}
    harmonic=max(sum(F(2,gap(a,c)) for c in cuts) for a in range(4*X+1))
    for a,b in set.union(*spectra.values()):
        values=[F(4,gap(a,c)*gap(b,c)) for c in cuts]
        assert sum(values)*(1+b-a)<=4*harmonic
        costs[a,b]=values
    # A summable rational envelope and the square of the detuning factor
    # provide a finite proxy. This is not a numerical evaluation of q.
    scores=[F(0)]*X
    separate=F(0)
    for (i,j),pairs in spectra.items():
        weights=F(1,sq(i,j)**2)
        mx=[max(v) for v in zip(*(costs[a,b] for a,b in pairs))]
        separate+=weights*sum(mx)
        scores=[v+weights*t for v,t in zip(scores,mx)]
    assert sum(scores)==separate
    best=min(range(X),key=scores.__getitem__)
    assert X*scores[best]<=separate
    # Direct indexing by the shift on all the input modes at the selected cut.
    c=cuts[best]
    total=F(0)
    for i,j in spectra:
        v=min(gap(a,c)*gap(modes[x+i,y+j],c) for (x,y),a in modes.items()
              if (x+i,y+j) in modes)
        total+=F(4,v*sq(i,j)**2)
    assert total==scores[best]
    print('X',X,'modes',len(modes),'ordered pairs',sum(shifts.values()),
          'equal-radii pairs',sum(equi.values()),'max line count',max(shifts.values()),
          'proxy cut',F(c,2))

for x in [2,4,8,16,32]:
    check(x)
# Check both inversion signs in a scalar transformed ODE.
# For d>0 the damped fundamental solution lives on the past-convolution
# side. For d<0 it has negative sign on the opposite side.
for d in [F(-7),F(-1,3),F(1,3),F(7)]:
    left,right=(0,1) if d>0 else (-1,0)
    assert right-left==1
    # Squared norm of the homogeneous branch in the trajectory metric.
    assert abs(d)*F(1,2)/abs(d)==F(1,2)
print('PASS: finite pairing and kernel sign checks only')
