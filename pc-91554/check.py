"""Exact finite tests in the real Laurent subfamily, and scalar budget tests."""
from fractions import Fraction as Q
from itertools import product

def add(x,y):
    return {k:x.get(k,0)+y.get(k,0) for k in x.keys()|y.keys() if x.get(k,0)+y.get(k,0)}
def mono(c,k=0):
    return {k:Q(c)} if c else {}
def times(x,y):
    z={}
    for i,c in x.items():
        for j,d in y.items():
            z=add(z,mono(c*d,i+j))
    return z
def adj(a):
    return [[{-k:x for k,x in a[j][i].items()} for j in range(2)] for i in range(2)]
def mul(a,b):
    return [[add(times(a[i][0],b[0][j]),times(a[i][1],b[1][j]))
             for j in range(2)] for i in range(2)]
def degree(a):
    return max(abs(k) for row in a for x in row for k in x)
def spin(f,b):
    return mul(mul(f,b),adj(f))
def gate(c,s,h=1):
    assert c*c+s*s==1
    return [[mono(c),mono(s,h)],[mono(-s,-h),mono(c)]]
def shift(n):
    return [[mono(1,n),{}],[{},mono(1,-n)]]
I=shift(0)
Z=[[mono(1),{}],[{},mono(-1)]]
X=[[{},mono(1)],[mono(1),{}]]
F1=gate(0,-1,-1)
F2=gate(0,1,1)
u=I
for d in range(1,65):
    u=mul(F1 if d%2 else F2,u)
    end=mul(gate(0,1,0),u) if d%2 else u
    assert end==shift(d)
print('Exact target including both phases for distances 1 through 64')

def rot(r):
    return (1-r*r)/(1+r*r), 2*r/(1+r*r)
cases=0
for r in [Q(0),Q(1),Q(-1),Q(1,2),Q(2,3),Q(-3,7)]:
    c,s=rot(r)
    f=gate(c,s)
    assert mul(f,adj(f))==I
    for b in (X,Z):
        out=spin(f,b)
        assert mul(out,out)==I
        assert degree(out)==(0 if not s else (2 if b==X else int(bool(c))))
        cases+=1
    for n in range(1,14):
        B=[[{},mono(1,n)],[mono(1,-n),{}]]
        for b in (B,spin(gate(0,1,0),B),spin(gate(Q(3,5),Q(4,5),0),B)):
            assert mul(b,b)==I and degree(b)==n
            out=spin(f,b)
            assert mul(out,out)==I
            a=b[1][0].get(n,0)
            assert out[0][1].get(n+2,0)==-s*s*a
            if not a: assert degree(out)<=n
            elif s: assert degree(out)==n+2
            cases+=1
print('Highest-mode and return checks:',cases)

count=0
for a,b,c in product(range(11),repeat=3):
    # Relative weights a=|v|, b=|d|. Verify equality after squaring the
    # two individually proportional speeds. Zero-transverse case included.
    lam=Q(a,a+b) if a+b else 0
    total=(a+b)**2+c*c
    assert a*a+(lam*c)**2==lam*lam*total
    assert b*b+((1-lam)*c)**2==(1-lam)**2*total
    count+=1
assert (3+5)**2> (3+4)**2+3**2 # naive split overcharges
print('Proportional speed identities:',count)
print('Naive transverse split fails on (3,4,3), as expected')
