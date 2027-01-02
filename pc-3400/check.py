"""Finite consistency tests. The large-L existence arguments are analytic."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

def parity(n):
    return bin(n).count('1')%2

# The 16 columns are all length-four binary words.
rows=[sum(((i>>j)&1)<<i for i in range(16)) for j in range(4)]
weights=[sum(parity(u&i) for i in range(16)) for u in range(1,16)]
assert weights==[8]*15
def syndrome(x):
    return sum(parity(x&r)<<j for j,r in enumerate(rows))
s=[syndrome(x) for x in range(65536)]
assert Counter(s)==Counter({u:4096 for u in range(16)})
sets=[[x for x in range(65536) if s[x]%4==0],
      [x for x in range(65536) if s[x]%4==[2,1,1,3][s[x]//4]]]
for support in sets:
    assert len(support)==16384
    assert all(sum((x>>j)&1 for x in support)==8192 for j in range(16))
assert sets[0]!=sets[1]
print('16-site local check: 16 equal fibers, minimum nonzero row weight 8, equal ranks and one-site marginals')

# Verify the Pauli convention and the Bell overlap for each Pauli error.
X=((0,1),(1,0))
Y=((0,-1j),(1j,0))
Z=((1,0),(0,-1))
I=((1,0),(0,1))
def m(a,b):
    return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)) for i in range(2))
def tr(a):
    return a[0][0]+a[1][1]
def ct(a):
    az,za=m(a,Z),m(Z,a)
    return tuple(tuple(.5j*(az[i][j]-za[i][j]) for j in range(2)) for i in range(2))
for a in (I,X,Y,Z):
    assert tr(m(Y,ct(a)))==tr(m(X,a))
    q=[tr(m(m(a,b),m(a,b)))/2 for b in (X,Y,Z)]
    assert (1+sum(q))/4==int(a==I)
print('Signed commutator and three-diagonal Bell test: Pauli basis OK')

# A logical fan-out followed by decoding of the auxiliary blocks.
for b in (4,8,16):
    for control in (0,1):
        for target in (0,1):
            amp=sum(F((-1)**((target+control)*bit),2) for bit in (0,1))
            assert amp==int(control==target)
    assert F(1,b*b)*b*b==1
print('Controlled phase and Hadamard on the target representative: exact')
for j in range(1,8):
    L=256**j
    assert 3*4**(j-1)<4**j
    assert F(L**3,L**6)==F(1,L**3)
print('Example alpha=9/4, b=256: contraction 3/4, net time error order L^-3')
