"""Exact endpoint check of the coherent nine-input postselection."""
from fractions import Fraction as Q
from math import prod

rho = ((1,0,0),(0,4,-3),(0,-3,4))
patterns = [[x]*4 + [(x+1)%3]*4 for x in range(3)]
def entry(a,b):
    return prod(rho[x][y] for x,y in zip(a,b))
R = [[entry(a,b) for b in patterns] for a in patterns]
assert R==[[256,0,0],[0,65536,0],[0,0,256]]
z = sum(R[x][x] for x in range(3))
prob = Q(z,3*9**8)
assert prob>0
weights = [Q(R[x][x],z) for x in range(3)]
assert weights==[Q(1,258),Q(128,129),Q(1,258)]
# For k = x-1, the off-diagonal contributes -2 rho[1][2] Re(omega^k).
scores = [Q(rho[1][1]+rho[2][2]-rho[1][2]*r,18) for r in [-1,2,-1]]
answer = sum(w*s for w,s in zip(weights,scores))
assert answer == Q(599,774) and Q(7,9)-answer==Q(1,258)
print('restricted matrix at scale 9^8',R)
print('branch probability',prob)
print('phase mixture',*weights)
print('individual fidelities',*scores)
print('output fidelity',answer)
print('loss',Q(7,9)-answer)
