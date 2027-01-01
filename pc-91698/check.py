"""Finite algebra checks. Python standard library. No gate samples are needed."""
from itertools import permutations,product
from fractions import Fraction
from math import comb

# Independent 2-qubit action on computational vectors, ignoring overall sign.
def bit(x,r):
    return (x>>r)&1

def G(w):
    a,b,c,d=w
    # Hadamard tensor Hadamard, CZ and SWAP in that order
    return (a+b+c+d,a+b-c-d,a-b+c-d,-a+b+c-d)

def pauli(w,p):
    a,b,c,d=p
    z=[0]*4
    for j in range(4):
        z[j^(2*a+c)]=w[j]*(-1)**(bit(j,1)*b+bit(j,0)*d)
    return tuple(z)

for p in product([0,1],repeat=4):
    a,b,c,d=p
    y=(d,c^b,b,a^d)
    u,v=[],[]
    for j in range(4):
        e=tuple(int(k==j) for k in range(4))
        u.extend(G(pauli(e,p)))
        v.extend(pauli(G(e),y))
    assert u==v or u==[-x for x in v]
print("All 16 signed conjugations agree up to Pauli sign")

# Bivariate polynomials over F2 as sets of powers (lambda,z).
def mul(A,B):
    C=set()
    for a,b in A:
        for c,d in B:C^={(a+c,b+d)}
    return C
def pmatrix():
    t={(1,0)}
    z={(0,1)}
    e={(0,0)}
    o=set()
    return [[t,z,o,o],[z,t,o,z],[o,o,t,e],[o,e,e,t]]
K=pmatrix()
P=set()
for pi in permutations(range(4)):
    v={(0,0)}
    for i,j in enumerate(pi):v=mul(v,K[i][j])
    P ^= v
assert P=={(4,0),(2,0),(2,1),(2,2),(0,2)}
for j in range(3):
    poly={2*j}
    poly^={j,j+1,j+2}
    poly^={2}
    assert poly
print("Characteristic polynomial powers:",sorted(P))

# Nonzero input can remain inside a proposed output interval iff
# the linear map to its exterior has deficient binary rank.
def spread(v):
    w=[]
    for i in range(0,len(v),4):
        a,b,c,d=v[i:i+4]
        w.extend([d,c^b,b,a^d])
    return [0,0]+w # shift right by one site

def full_rank(rows,n):
    basis=[0]*n
    size=0
    for u in rows:
        while u:
            p=u.bit_length()-1
            if basis[p]:
                u^=basis[p]
            else:
                basis[p]=u
                size+=1
                break
        if size==n:return True
    return False

count=0
for L in range(1,21):
    for offset in range(2):
        a=[0]*(2*offset)+[1<<j for j in range(2*L)]
        for t in range(1,2*(L+8)+1):
            a=spread(a+[0]*((-len(a))%4))
            while a[-2:]==[0,0]:a=a[:-2]
            if t>=2*(L+5):
                for left in range(0,len(a),2):
                    assert full_rank(a[:left]+a[left+2*L:],2*L)
                    count+=1
print("Full exterior ranks through L=20, both parities:",count)

# Exact interpolation factor with equispaced samples, and size of the
# determinant used in the almost-sure estimate.
for N in range(1,41):
    nodes=[Fraction(j+1,N+1) for j in range(N+1)]
    weight=[]
    for i,x in enumerate(nodes):
        v=Fraction(1)
        for j,y in enumerate(nodes):
            if j!=i:v*=y/(y-x)
        weight.append(v)
    assert sum(weight)==1
    assert all(abs(w)==comb(N+1,j+1) for j,w in enumerate(weight))
for L in range(1,201):
    dim=6*4**(L-1)
    assert dim==6+18*(4**(L-1)-1)//3
    assert 2*16*(2*L+4)*dim<=288*L*4**L
print("Interpolation checks through degree 40 and degree budgets through L=200")
