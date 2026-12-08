"""Rational checks for the constants, the Gram matrix, and all Bell patterns.
No floating-point comparison or optimizer. Run with assertions enabled.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations
from math import factorial, prod
from collections import Counter

if not __debug__:
    raise RuntimeError("Do not disable assertions")

d = Q(1,6250)
assert Q(3,4) - d/16 == Q(74999,100000)
W = Q(69,25)  # 2.76
assert Q(11,2)/(2-3*d) <= W
sqrt6_hi = Q(49,20)
assert sqrt6_hi**2 > 6
T = 9*W + 6*(sqrt6_hi+Q(3,2)) + 3*(6+3*d/2)
assert T < 68
sigma = 34 + 2*W + Q(7,4)
assert sigma < 42
assert (W+Q(7,4)+2*42)*d < 1
assert 42/(1-2*42*d) < 43
print("Sections 2-3: W/delta <=",W,"T/delta <=",T,"sector variance/delta <=",sigma)
e = 46*d
c = 43*d
L = e + 2*c
assert 1 - Q(93,2)*d > 0
tie0 = 1 - (1-Q(93,2)*d)**2/4 + (47*d)**2/8 + (Q(239,2)*d)**2/2
assert tie0 < Q(755,1000) < Q(869,1000)**2
omitted = 2*(e+c) + e*c + L
assert omitted < Q(1,20)
E = (4+e)*e + (Q(869,1000)+Q(1,20))**2/2 + (2+L)*L
assert E < Q(495,1000)
assert 2-2*E > Q(101,100) > 1+d/4
print("Sections 4-5: leading tie error <=",tie0,"omission norm <=",omitted)
print("Decision error sum <=",E,"failure trace >=",2-2*E,"versus <=",1+d/4)
# Each row below represents a row of the isometry multiplied by sqrt(den[i]).
B = ((1,0,1,0,1,1),(0,1,0,1,1,-1),(1,0,-1,0,0,0),
     (0,1,0,-1,0,0),(1,0,1,0,-1,-1),(0,1,0,1,-1,1))
den = (4,4,2,2,4,4)
for i in range(6):
    for j in range(6):
        assert sum(Q(row[i]*row[j],d0) for row,d0 in zip(B,den)) == int(i==j)
def amp(word,i,j):
    cols = (i,2+j,4,5)
    return sum(prod(B[row][col] for row,col in zip(word,order)) for order in permutations(cols))
totals = [Q(0)]*4
success = [Q(0)]*4
patterns = [0]*4
full = 0
me = Q(0)
for word in combinations_with_replacement(range(6),4):
    full += 1
    mult = prod(factorial(k) for k in Counter(word).values())
    common = mult * prod(den[row] for row in word)
    a,b,c0,d0 = (amp(word,i,j) for i in range(2) for j in range(2))
    q = [Q(x*x,2*common) for x in (a+d0,a-d0,b+c0,b-c0)]
    if 2*abs(a*d0-b*c0)==a*a+b*b+c0*c0+d0*d0:
        me += sum(q)/4
    for i in range(4):
        totals[i] += q[i]
        if q[i] and q[i] == sum(q):
            patterns[i] += 1
            success[i] += q[i]
assert full == 126 and totals == [1]*4
print("Bell order Phi+, Phi-, Psi+, Psi-")
print("Pattern count",full,"unique counts",patterns)
print("Per-input success",*[str(p) for p in success],"mean",sum(success)/4)
assert success == [Q(1,4),Q(1,4),1,1] and sum(success)/4 == me == Q(5,8)
print("Exact arithmetic passed. Universal inequalities require the written proofs.")

# Resource contrast only. In each polarization sector use a normalized 4x4
# Hadamard, with columns (A, B, auxiliary 1, auxiliary 2). Supply an equal
# superposition of *both* ancillary photons in one sector or both in the other.
# These four ancillary modes carry a rank-four one-particle density, outside
# the theorem. Each amplitude below has common factor (1/2)^4 / sqrt(2)
# from the interferometer and the ancilla, then 1/sqrt(2) from the Bell input.
H = ((1,1,1,1),(1,-1,1,-1),(1,1,-1,-1),(1,-1,-1,1))
def h_entry(i,k):
    return H[i%4][k//2] if i//4==k%2 else 0
def contrast(word,i,j):
    return sum(prod(h_entry(r,c) for r,c in zip(word,cols))
               for h0 in (0,1) for cols in permutations((i,2+j,4+h0,6+h0)))
totals=[Q(0)]*4
success=[Q(0)]*4
for word in combinations_with_replacement(range(8),4):
    mult = prod(factorial(k) for k in Counter(word).values())
    a,b,c0,d0 = (contrast(word,i,j) for i in range(2) for j in range(2))
    q = [Q(x*x,1024*mult) for x in (a+d0,a-d0,b+c0,b-c0)]
    for i in range(4):
        totals[i]+=q[i]
        if q[i] and q[i]==sum(q):
            success[i]+=q[i]
assert totals == [1]*4 and success == [Q(1,2),Q(1,2),1,1]
print("Outside-model check: rank-four auxiliary pair gives",*[str(x) for x in success],"mean",sum(success)/4)
