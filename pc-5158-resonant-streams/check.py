"""Independent exact tests of the controlled exchange, a word sweep and drive order."""
from itertools import product
from fractions import Fraction as F
from collections import defaultdict
from math import prod, factorial

# Three system bits (center, left, right), four thermal spin bits, two record bits.
# Probability of central bit 0 (+ spin) conditional on neighbor pattern.
# Ising example exp(4 beta J)=3.
up=[F(1,4),F(1,2),F(1,2),F(3,4)]
def bit(x,i):return (x>>i)&1
def weight(y):
    return prod(1-u if bit(y,i) else u for i,u in enumerate(up))/4
def apply(x,y,record=True):
    c=x>>1
    d=bit(y,c)^bit(x,0)
    return x^d,y^(d<<c)^((c<<4) if record else 0)
def energy(x,y):
    def spin(v):return 1-2*v
    def field(c):return spin(bit(c,0))+spin(bit(c,1))
    return spin(x&1)*field(x>>1)+sum(spin(bit(y,c))*field(c) for c in range(4))
for x in range(8):
    for y in range(64):
        a,b=apply(x,y)
        assert apply(a,b)==(x,y) and energy(x,y)==energy(a,b)
def reduced(x,t,record):
    out=defaultdict(F)
    for y in range(64):
        a,b=apply(x,y,record)
        c,d=apply(t,y,record)
        if b==d:out[a,c]+=weight(y)
    return dict(out)
count=0
for x,t in product(range(8),repeat=2):
    c=x>>1
    expected={} if x!=t else {(2*c,2*c):up[c],(2*c+1,2*c+1):1-up[c]}
    assert reduced(x,t,True)==expected
    count+=int(reduced(x,t,False)!=expected)
assert count>0
print('Thermal gate: 512 involution/energy cases and 64 matrix units passed.')
print('Mismatched matrix units if record is omitted:',count)
# Test the adjoint of the five-site sweep on every nonconstant Pauli word.
# Letters 0,1,2,3 = I,Z,X,Y. Use p=1/4 to test an exact contact mixture.
N=5
p=F(1,4)
u=F(3,2)
def sweep(w):
    coeff={w:F(1)}
    for i in range(N):
        a,b=(i-1)%N,(i+1)%N
        g=defaultdict(F)
        for v,x in coeff.items():
            g[v]+=(1-p)*x
            if max(v[a],v[i],v[b])>1:continue
            if v[i]==0:g[v]+=p*x
            else:
                for j in (a,b):
                    vv=list(v)
                    vv[i]=0
                    vv[j]^=1
                    g[tuple(vv)]-=p*x/4
        coeff=g
    return coeff
def size(w):return N-w.count(0)
for w in product(range(4),repeat=N):
    k=size(w)
    if k:
        cost=sum(abs(c)*u**size(v) for v,c in sweep(w).items() if size(v))
        assert cost<=u**k*(1-p/2)**((k+2)//3)
print('Five-site sweep: 1023 nonconstant Pauli words passed.')
# The free noncommutative power series has letters A (mean) and B (drive).
def mul(x,y):
    ans=defaultdict(F)
    for s,c in x.items():
        for t,d in y.items():
            if len(s+t)<=3:ans[s+t]+=c*d
    return {s:c for s,c in ans.items() if c}
def exp3(scale,sign):
    return {''.join(v):scale**n*sign**v.count('B')/factorial(n)
            for n in range(4) for v in product('AB',repeat=n)}
def echo(pieces):
    u={'':F(1)}
    for a,b in pieces:u=mul(exp3(a,b),u)
    return mul(exp3(F(-1),0),u)
one=echo([(F(1,8),1),(F(1,4),-1),(F(1,8),1),(F(1,2),0)])
two=echo([(F(1,4),1),(F(1,4),-1),(F(1,2),0)])
assert min(len(x) for x in one if x)==3
assert min(len(x) for x in two if x)==2
print('First relative drive term: degree 3 for symmetric half, degree 2 for asymmetric control.')
