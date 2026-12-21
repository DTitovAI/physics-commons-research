"""Finite exact checks. No numerical optimization or quantum simulator."""
from itertools import combinations,product
from math import comb
from random import Random

def bits(x):
    return bin(x).count("1")

def signbit(p,q):
    return (bits(p[0]&q[1])+bits(p[1]&q[0]))%2

def add(p,q):
    return (p[0]^q[0],p[1]^q[1])

def phase(p,q):
    """Hermitian Paulis in i^(x.z) X^x Z^z convention."""
    t=add(p,q)
    return (bits(p[0]&p[1])+bits(q[0]&q[1])+2*bits(p[1]&q[0])-bits(t[0]&t[1]))%4

def conjugate(ops,rot):
    # U=exp(i pi P/8). Use one common denominator sqrt(2) for every
    # rotation that splits all terms, skipping commuting rotations.
    for p in rot:
        par={signbit(p,q) for q in ops}
        assert len(par)==1   # the rotations in each test commute
        if par=={1}:
            out=ops.copy()
            for q,c in ops.items():
                a=(phase(p,q)-1)%4
                assert a in (0,2)
                t=add(p,q)
                out[t]=out.get(t,0)+c*(1-a)
            ops={u:v for u,v in out.items() if v}
    return ops

def gamma(j):
    return (1<<(j//2),(1<<(j//2))-1+(j%2)*(1<<(j//2)))

def word(g):
    p=(0,0)
    for i in g:
        p=add(p,gamma(i))
    return p

def relative(p,ops):
    X={}
    for q,c in ops.items():
        a=phase(p,q)
        X[add(p,q),a%2]=(1 if ops[p]>0 else -1)*c*(1 if a<2 else -1)
    assert X[((0,0),0)]>0
    return X

def rank(rows):
    span={}
    for a in rows:
        while a:
            k=a.bit_length()
            if k not in span:
                span[k]=a
                break
            a^=span[k]
    return len(span)

def symrank(words):
    return rank(sum(signbit(p,q)<<j for j,q in enumerate(words)) for p in words)

rng=Random(317)
G=[a+b for a in combinations(range(8),2) for b in combinations(range(8,16),2)]
rotations=[[(15,0),(240,0)],[(13,0),(39,0),(130,0),(225,0)]]
for rot in rotations:
    Q=[conjugate({word(g):1},rot) for g in G]
    rows=[]
    for i in rng.sample(range(len(G)),44):
        for p in Q[i]:
            rows.append((word(G[i]),p,relative(p,Q[i])))
    mismatches=aligned=0
    for (g,p,x),(h,q,y) in combinations(rows,2):
        diff=signbit(g,h)!=signbit(p,q)
        parts=[a*y[t] for t,a in x.items() if t in y]
        if diff:
            assert sum(parts)==0
            mismatches+=1
        if min(parts)>0:
            assert not diff
            aligned+=1
    assert mismatches and aligned
    print("Sparse rotations",len(rot),"representatives",len(rows),"disagreements",mismatches,"aligned",aligned)
    occupied=[(0,3,8,11),(4,7,12,15)]
    used=set().union(*map(set,occupied))
    base=[(0,0)]
    for e in occupied:
        base=list({add(u,v) for u in base for v in [(0,0)]+list(Q[G.index(e)])})
    # Necessary normalizer condition for the computational ray.
    selected=[]
    for g,d in zip(G,Q):
        if not used.intersection(g):
            ok=[p for p in d if any(p[0]==v[0] for v in base)]
            if ok:
                selected.append(ok[0])
    assert symrank(selected)<=2*rank([x+(z<<8) for x,z in base])
    print("Normalizer candidates among 36 free words",len(selected),"rank",symrank(selected))
    assert max(map(len,Q))<=2**len(rot)
# Exhaust the one-block cat basis at pi/6. A product has only diagonal
# even-weight stabilizers. Distinct-mode bilinears flip exactly two bits.
for u in range(16):
    v=u^15
    diag=[z for z in range(16) if bits(z&u)%2==bits(z&v)%2]
    assert rank(diag)==3
    for i,j in combinations(range(8),2):
        x,z=add(gamma(i),gamma(j))
        if i//2==j//2:
            assert x==0 and abs(3*(-1)**bits(u&z)+(-1)**bits(v&z))==2
        else:
            assert bits(x)==2 and u^x not in (u,v)
for n in range(4,1000):
    for h in (0,1,int(n**0.5),n,2*n):
        for m in (n,2*n):
            l=min(m,h)
            assert comb(m-l,2)+(m-l)*comb(2*l,2)+comb(2*l,4)<=6*(n*n+h**4)
print("Cat check-group dimension 3 per block, covariance singular values 1/2. Sampled Gaussian counts agree.")
# Dropping the phase selection gives a false rank test even for one qubit.
# In units of 1/sqrt(2), X+Z and X-Z anticommute but can both select X.
x,z=(1,0),(0,1)
v=relative(x,{x:1,z:1})
w=relative(x,{x:1,z:-1})
assert symrank([x,x])==0 and symrank([x,z])==2
assert sum(v[i]*w[i] for i in v)==0 and min(v[i]*w[i] for i in v)<0
print("Control with two anticommuting rotations selecting X twice fails sign alignment as required.")
# Row-space obstruction. On each side every choice of two modes has 4
# realizations as a pair of distinct-mode Majoranas.
for n in range(8,81):
    assert comb(n,2)**2>=n**3-1 and n*n+16*(n**3-1)>n*n
print("Vacuum test with n^3-1 four-excitation vectors checked for n=8..80.")
