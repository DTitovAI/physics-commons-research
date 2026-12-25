"""Finite algebra, density and asymmetric-decoration checks. Standard library."""
from fractions import Fraction as F
from math import sqrt,pi
import itertools

def inequalities():
    c=F(2,3)
    for i,j in itertools.product(range(81,121),repeat=2):
        a,b=F(i,120),F(j,120)
        assert a*b>a-b
        assert (a*b+a-b)**2/(4*a*b)>=(2*a-1)**2/(4*a)
        assert (2*a-1)**2/(4*a)-F(3,4)*(a-c)==(a-1)**2/(4*a)
        assert (a+b-2*c-a*b)/2==-F(1,6)-(1-a)*(1-b)/2
    print("disk-cut and triple constraints checked on 1600 rational diameter pairs")

def density():
    # C by integrating the power series in (4) with a geometric tail.
    from math import comb
    N=26
    lo=sum(sum(F(comb(k,j)*3**(k-j),12**k*(2*j+1)*(k+1)) for j in range(k+1)) for k in range(N))
    hi=lo+F(3,2)*F(1,3)**N
    assert F(85327608831,10**11)<1/hi<1/lo<F(85327608832,10**11)
    print("rigorous density enclosure: (0.85327608831, 0.85327608832)")
    # Independent comparison with 1/(2 sqrt(3) Lambda(pi/3)).
    # Group the Fourier series for the Lobachevsky function in triples.
    other=1/(1.5*sum(1/(3*k+1)**2-1/(3*k+2)**2 for k in range(100000)))
    assert abs(other-float(1/lo))<1e-10
    print("independent Lobachevsky-series comparison",format(other,'.12f'))

def refined_star():
    # Axial coordinates in a triangular lattice. The old mesh has side sqrt(3).
    def norm(v): return v[0]**2+v[1]**2+v[0]*v[1]
    def add(a,b):return (a[0]+b[0],a[1]+b[1])
    p=(1,1)
    q=(-1,2)
    assert norm(p)==norm(q)==norm((2,-1))==3
    vertices={(i-j,i+2*j) for i,j in itertools.product(range(-15,16),repeat=2)}
    centers={add(v,s) for v in vertices for s in [(0,1),(0,2)]}
    assert not centers & vertices
    fine=vertices|centers
    steps=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
    for i,j in itertools.product(range(-8,9),repeat=2):
        site=i,j
        assert site in fine and all(add(site,s) in fine for s in steps)
        if site in centers:
            assert sum(add(site,s) in vertices for s in steps)==3
    print("tetrahedral refinement: all 289 interior sites have six unit neighbors")

if __name__=="__main__":
    inequalities()
    density()
    refined_star()
