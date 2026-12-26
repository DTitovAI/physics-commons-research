"""Finite consistency checks, independent of the general analytic proof."""
from fractions import Fraction as Q
from math import pi, sqrt, log, ceil, log1p, exp as exponential

if not __debug__:
    raise RuntimeError("run without -O")

# delta = 1/8. A convex piecewise-linear profile with exact right slopes.
# Includes huge skipped levels and clusters of tiny intervals.
breaks = [Q(0), Q(1,8), Q(1,8)+Q(1,2**24), Q(11), Q(11)+Q(1,2**18), Q(100)]
slopes = [2**n for n in (8,32,40,48,104,256)]
def m(s):
    return slopes[max([i for i,x in enumerate(breaks) if x<=s] or [0])]
def F(s):
    return slopes[0]*s+sum((slopes[i]-slopes[i-1])*max(0,s-breaks[i])
                           for i in range(1,len(breaks)))
bad = good = 0
for center in breaks:
    for exp in range(42):
        for sign in (-1,0,1):
            s = center+sign*Q(1,2**exp)
            M = m(s)
            rho = Q(1,2**((M.bit_length()-1)//8))
            if 2*m(s-8*rho)<M or m(s+8*rho)>2*M:
                assert min(abs(s-b) for b in breaks[1:])<=8*rho
                bad += 1
            elif 8*rho<1:
                L = M*rho
                assert F(s)-F(s-1)>=4*L
                assert F(s+8*rho)-F(s)<=16*L
                assert F(s)-F(s-rho)>=L/2
                good += 1
assert min(bad,good)>0
print("PASS exact slope checks at jumps", bad, "excluded samples and",good,"usable samples")

# Local normalized exponential polynomial with multiple zeros:
# h(z)=exp(L*z)*((1+exp(L*z/p))/2)^p, h(0)=1.
# On the real axis the normalized log derivative is between 1 and 2.
# Count all explicit zeros including multiplicities at radius 5.
cases = 0
for L in (1000,10000,1000000):
    for p in (1,7,L//8,L):
        count = sum(2*p for j in range(ceil(5*L/(2*pi*p))+1)
                    if (2*j+1)*pi*p/L < 5)
        assert count <= 16*L/log(7/5)
        for x in (-2,-1,-0.5,0,1,8):
            t = x*L/p
            u = x+p/L*(max(t,0)+log1p(exponential(-abs(t)))-log(2))
            if x <= -1: assert u <= -0.5
            assert u <= 16
        cases += 1
assert 10+sqrt(1+pi*pi)<20
print("PASS exponential polynomial patches and translated image disks", cases)

# Strongly inhomogeneous siblings. Compare prefix products using exact
# arithmetic even across a single huge slope jump. delta=1/8.
alpha = Q(1,8)
def visit(r, mass, parents, level, path):
    if level==5:
        assert all(parent>=2*r for parent in parents)
        assert mass**2 <= r**3  # t = 3/2 at these finite sizes
        return 1
    total = 0
    exp = 32+8*level+ (4096 if path%5==2 else 0)
    scale = 2**exp
    N = (2**(7*exp//8))**2//4
    child = r*alpha/scale
    for branch in (0,1,2):  # representative children, mass uses full N
        total += visit(child,mass/N,parents+[2*child],level+1,3*path+branch)
    return total
print("PASS variable prefix scales",visit(Q(1,2),Q(1),[],0,0),"sample paths")
