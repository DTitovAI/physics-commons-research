"""Exact small-system tests for PC-90007 with integer two-copy insertions."""
from itertools import product, combinations
from math import comb, factorial
from fractions import Fraction as F
from collections import defaultdict, Counter

L=4
N=1<<L
bit=lambda x,i:(x>>i)&1
def hop(x,i,j):
    # Apply the fermion operators by explicit occupation-order signs.
    if bit(x,i)==bit(x,j): return None,0
    if bit(x,i): i,j=j,i
    z=x^(1<<j)
    sg=(-1)**((x&((1<<j)-1)).bit_count()+(z&((1<<i)-1)).bit_count())
    assert sg==((-1)**(x.bit_count()-1) if {i,j}=={0,L-1} else 1)
    return z^(1<<i),sg
ops={}
for x in range(N):
    for i in range(L):
        j=(i+1)%L
        # J=1,U=2. Multiply H by 2 and suppress the common -i.
        z,sg=hop(x,i,j)
        ops[x,i]=[(x,1 if bit(x,i)==bit(x,j) else -1)]
        if sg: ops[x,i].append((z,-2*sg))
initial={(x,x,y,y):1 for x in range(N) for y in range(N)}
def insert(v,i):
    out=defaultdict(int)
    for (x,r,y,s),c in v.items():
        for z,u in ops[x,i]:out[z,r,y,s]+=c*u
        for z,u in ops[y,i]:out[x,r,z,s]+=c*u
    return {k:c for k,c in out.items() if c}
def classified(seq,marks):
    intervals=[(i,0) for i in range(L)]
    bottom=set(intervals)
    vertices=set(intervals)
    adj=defaultdict(set)
    for t,(typ,i) in enumerate(seq):
        if typ=='M':
            intervals[i]=(i,t+1);vertices.add(intervals[i])
        elif t in marks:
            u,v=intervals[i],intervals[(i+1)%L]
            adj[u].add(v);adj[v].add(u)
    top=set(intervals)
    comp=[]
    while vertices:
        seen=set();stack=[vertices.pop()]
        while stack:
            u=stack.pop()
            if u in seen:continue
            seen.add(u);stack.extend(adj[u]-seen)
        vertices-=seen
        if seen&top and seen&bottom:comp.append(frozenset(seen))
    return comp
total=Counter()
def test(seq):
    def recur(t,marks,V):
        if t==len(seq):
            c=classified(seq,marks)
            r=len(c)
            assert sum((-1)**(j+1)*comb(r,j) for j in range(1,r+1))==int(r>0)
            total['mark patterns']+=1
            for v in V:
                same=all(v.get((y,b,x,d),0)==a for (x,b,y,d),a in v.items())
                if not r:
                    assert same
                    assert all(x.bit_count()==y.bit_count() for x,b,y,d in v)
                    total['nonzero disconnected']+=bool(v)
                else:
                    total['antisymmetric signal']+=not same
                    if r>=2:total['multiple crossings']+=1
            return
        typ,i=seq[t]
        if typ=='M':
            dest=[]
            for v in V:
                blocks=[{},{}]
                for (x,b,y,d),a in v.items():
                    if bit(x,i)==bit(y,i):blocks[bit(x,i)][x,b,y,d]=a
                dest.extend(blocks)
            recur(t+1,marks,dest)
        else:
            recur(t+1,marks,V)
            recur(t+1,marks|{t},[insert(v,i) for v in V])
    recur(0,set(),[initial])
for seq in ['G3 M0 G0 M1 G2 M3 G3 M2 G1','M2 G1 G3 M0 G2 M3 G0 M1 G3 M2',
            'G2 M0 G3 G0 M1 G3','M3 M2 G0 G1 M0 G2 M1 G3 M2 G1 M3']:
    test([(s[0],int(s[1])) for s in seq.split()])
assert all(total[k]>0 for k in ['nonzero disconnected','antisymmetric signal','multiple crossings'])
print('Doubled Dyson coefficients including wrap sign, all outcomes PASS',dict(total))
T=[1]
for k in range(1,41):
    f=sum(T[i]*T[j]*T[k-1-i-j] for i in range(k) for j in range(k-i))
    assert f*(2*k+1)==comb(3*k,k) and f*4**k<=27**k
    assert 2*2**(k-1)*2*k*f*2**k<=2*k*27**k
    T.append(f)
print('Three-slot coefficients and counting factors k=1..40 PASS')
for length in [4,10,200,10**6]:
    A=F(1,64*length**2)
    assert A<1 and A/(1-A)<=2*A
    assert 3*length*2*A < F(1,4) and length**2*2*A < F(1,16)
print("Threshold arithmetic PASS. These finite checks supplement the uniform proof.")
