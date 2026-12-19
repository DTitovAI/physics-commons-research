"""Exact small-case regressions, standard library only. Run without -O."""
from itertools import product
from functools import lru_cache
from collections import Counter

# Permutations, rightmost first.
def inv(p):
    a = [0]*len(p)
    for i,j in enumerate(p):
        a[j] = i
    return tuple(a)

def mul(p,q):
    return tuple(p[j] for j in q)

def wire(r):
    h=1<<r
    def shift(u,v):
        return tuple(e*h+(j+t)%h for e,t in enumerate((u,v)) for j in range(h))
    I=shift(0,0)
    A=tuple(range(h,2*h))+tuple((-j)%h for j in range(h))
    B=mul(shift(1,0),inv(A))
    J=mul(inv(A),B)
    assert mul(J,J)==I and J!=I
    for P in A,B:
        P2=mul(P,P)
        assert P2!=I and mul(P2,P2)==I
    def deriv(F,mask):
        return tuple(mul(P,inv(F[i^mask])) for i,P in enumerate(F))
    F=I,I,A,B
    for mask in 2,1,2:
        F=deriv(F,mask)
    for j in range(r+1):
        T=shift(-(1<<j),-(1<<j))
        assert F==(T,T,inv(T),inv(T)) and (T==I)==(j==r)
        F=deriv(F,2)
    # Identical branch permutations kill the two-address mechanism.
    assert deriv(deriv((I,I,A,A),2),1)==(I,)*4

for r in range(2,12):
    wire(r)
print("Wire permutations r=2..11, identities through first trivial shift and equal-branch controls: OK")

# Monomial matrices as images (row, exponent) for each column.
M=256
def mm(p,q):
    return tuple((p[j][0],(p[j][1]+s)%M) for j,s in q)
def adj(p):
    q=[None]*len(p)
    for i,(j,s) in enumerate(p):
        q[j]=(i,-s%M)
    return tuple(q)
@lru_cache(None)
def probes(q):
    return tuple(tuple((i^x, M//2*((i&z).bit_count()%2)) for i in range(q))
                 for x,z in product(range(q),repeat=2))
@lru_cache(None)
def paulis(q):
    return {tuple((j,(s+a)%M) for j,s in p)
            for p in probes(q) for a in range(0,M,M//4)}
@lru_cache(None)
def member(p,l):
    if l==1:
        return p in paulis(len(p))
    return all(member(mm(mm(p,a),adj(p)),l-1) for a in probes(len(p)))
def level(p):
    return next(j for j in range(1,10) if member(p,j))
def period(p):
    for j in range(10):
        if p in paulis(len(p)):
            return j
        p=mm(p,p)
    return None
def ctrl(p):
    return tuple((j,0) for j in range(len(p)))+tuple((j+len(p),s) for j,s in p)

cases=0
for k,m in product(range(3,8),range(1,7)):
    e=M//(1<<k)
    b=M//(1<<(m+2))
    U=((1,(b+e//2)%M),(0,(b-e//2)%M))
    assert period(U)==m and level(U)==k
    assert level(ctrl(U))==max(k+1,m+2)
    cases+=1
print("Single-qubit maximizers, full monomial Pauli recursion:",cases)
assert level(ctrl(((0,0),(1,0))))==1
assert level(ctrl(((0,1),(1,1))))==8
print("Same projective identity, strict controlled levels 1 and 8: OK")

# A complete small alphabet check in dimension 2 over Q(i).
# Gaussian integers stored as complex numbers. All operations below use
# small integers and dyadic fractions exactly representable in binary64.
def prod(a,b):
    return tuple(a[2*i]*b[j]+a[2*i+1]*b[2+j] for i,j in product(range(2),repeat=2))
def star(a):
    return tuple(a[i].conjugate() for i in (0,2,1,3))
words=((1,0,0,1),(0,1,1,0),(0,-1j,1j,0),(1,0,0,-1))
gauss=[a+b*1j for a,b in product(range(-2,3),repeat=2) if abs(a)+abs(b)<=2]
table={}
for a,b,c,d in product(gauss,repeat=4):
    W=tuple(x/2 for x in (a+d,b-1j*c,b+1j*c,a-d))
    if prod(W,star(W))==words[0]:
        table[W]=tuple(prod(prod(W,P),star(W)) for P in words)
seen={tuple(z*x for x in P) for P in words for z in (1,-1,1j,-1j)}
assert seen<=table.keys()
sizes=[len(seen)]
while True:
    new={W for W,children in table.items() if set(children)<=seen}
    assert seen<=new
    if seen==new:
        break
    seen=new
    sizes.append(len(new))
assert all(prod(c,c)==words[0] for W in seen for c in table[W])
print("G(2,2) candidates, unitary roots, cumulative table sizes:",len(gauss)**4,len(table),sizes)
print("All exact regressions passed.")
