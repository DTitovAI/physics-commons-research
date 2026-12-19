"""Independent coordinate and directional checks. Use Python with NumPy."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
import json
import contact
if not __debug__: raise RuntimeError('Enable assertions')
def axis(row):
    # Multiplication by each of two basis elements, not relative rotations.
    def act(b):
        w,x,y,z=row
        r=contact.mul(contact.mul(row,b),[w,-x,-y,-z])
        return [t/sum(u*u for u in row) for t in r[1:]]
    return act([0,1,0,0]),act([0,0,0,1])
def diff(a,b):return [x-y for x,y in zip(a,b)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def direct(left,right):
    p,u=axis(left);q,v=axis(right)
    n=[u[i]*v[j]-u[j]*v[i] for i,j in ((1,2),(2,0),(0,1))]
    d=diff(p,q)
    return dot(n,d)**2/dot(n,n) if dot(n,n) else dot(d,d)
def check(data):
    return min(direct(a,b) for a,b in combinations(data,2))
def phi(r): return (2*r/(1+r))**2
d=json.loads(Path('witness.json').read_text())
q=[list(map(Q,r)) for r in d['q']]
inp=[list(map(Q,r.split())) for r in Path('input.txt').read_text().splitlines()]
y=check(inp);z=check(q)
assert phi(Q('0.611963'))<y<phi(Q('0.611963075'))<phi(Q('0.61196307717412998519607808832266893513849'))<z<phi(Q('0.611964'))
assert z<Q('0.58578') and (2-z)**2>2
assert direct([Q(1),0,0,0],[Q(0),0,0,1])==4
print('Direct axes: published bound passes; refined bound passes; 0.611964 and target fail for this witness.')
# Exact derivatives along a non-coordinate direction by interpolation through nine samples.
v=[Q((7*i+3)%17-8,19) for i in range(24)]
def shifted(k):
    return [q[0]]+[contact.mul(q[j+1],[1]+[k*t for t in v[3*j:3*j+3]]) for j in range(8)]
def values(k):
    P=shifted(k)
    for i,j in combinations(range(9),2):
        w,x,y,z=contact.rel(P[i],P[j])
        yield 4*y*y*z*z,(x*x+y*y)*(w*w+z*z)
samples=[list(values(k)) for k in range(-4,5)]
def poly(a):
    out=[Q(0)]*9
    for i,y in enumerate(a):
        p=[y]
        for j in range(9):
            if j==i:continue
            p=[(t+(4-j)*s)/(i-j) for t,s in zip([0]+p,p+[0])]
        out=[a+b for a,b in zip(out,p)]
    return out
for k,(i,j) in enumerate(combinations(range(9),2)):
    ix,N,C=contact.jets(q,i,j,[Q(0)]*24)
    assert N[0]/C[0]==direct(q[i],q[j])
    h=[v[l] for l in ix]
    for t,(value,g,H) in enumerate((N,C)):
        p=poly([s[k][t] for s in samples])
        assert p[0]==value and p[1]==dot(g,h) and 2*p[2]==dot(h,[dot(row,h) for row in H])
print('36 direct distances agree exactly; all 72 directional first and second derivative checks pass.')
