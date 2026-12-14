"""Exact finite tests of the transfer and of the alternating masks. Standard library."""
from fractions import Fraction as F
from itertools import product
assert __debug__
# Unit cells J centred on integers, width 2, after a dilation by 1/2.
# Enlarged cells include both endpoints for a conservative overlap test.
count = zeros = 0
for A in (F(3,2), F(2), F(11,3)):
    grid = [F(i,2) for i in range(-20,21)]
    cells = [2*j for j in range(-4,5)]
    stars = [[x for x in grid if abs(x-c)<=A] for c in cells]
    N = -(-A.numerator//A.denominator) + 2
    assert max(sum(x in s for s in stars) for x in grid)<=N
    for data in product(range(3),repeat=4):
        D = {x:F(data[i%4],i+1) for i,x in enumerate(grid)}
        # saturate (3) or take a smaller admissible value on each cell
        incoming = dict.fromkeys(grid,F(0))
        before = F(0)
        for j,star in enumerate(stars):
            denom = sum(D[x] for x in star)
            mass = F(3*(1+j%3),3) * denom
            before += mass
            if denom:
                for x in star:
                    incoming[x] += mass * D[x] / denom
            else:
                zeros += 1
                assert mass==0
        assert sum(incoming.values()) == before
        assert all(incoming[x]<=3*N*D[x] for x in grid)
        count += 1
print("transfer tests",count,"zero denominators",zeros)
# Exact primitive and square on each linear piece of the triangle.
ends = [1,-1,1]
assert sum(F(a+b,4) for a,b in zip(ends,ends[1:]))==0
assert sum(F(a*a+a*b+b*b,6) for a,b in zip(ends,ends[1:]))==F(1,3)
# Closed neighbourhoods of both supports cannot meet on the circle.
assert 2*F(1,20)<F(1,8)
for j in range(1,1001):
    # K_(2j-1) >= 16*2^(2j-1)
    assert 20*j < (16*2**(2*j-1))**2
print("triangle mean 0, second moment 1/3, mask separation and 1000 radius tests passed")
