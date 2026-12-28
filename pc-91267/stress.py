"""Independent moment checks and an exact homometric many-visit example."""
from fractions import Fraction as Q
from math import comb
from collections import Counter
if not __debug__:raise SystemExit("Enable assertions")
def mul(a,b):
    c=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def power(a,n):
    c=[Q(1)]
    for i in range(n):c=mul(c,a)
    return c
def derivative(a):return [i*x for i,x in enumerate(a) if i]
def integ(a):return sum(2*x/(i+1) for i,x in enumerate(a) if i%2==0)
# Polynomial jet test on [-1,1], with zero extension. It tests calculus,
# not C-infinity of the zero extension.
f=[c/20 for c in power([Q(1),Q(0),Q(-1)],6)]
g=derivative(f); slope=derivative(g)
# Form the h^2 term directly by translating both endpoints.
m2=[f[i]*comb(i,3)/4 for i in range(3,len(f))]
for r in range(2,11):
    left=r*integ(mul(power(g,r-1),m2))
    right=-Q(r*(r-1),24)*integ(mul(power(g,r-2),mul(slope,slope)))
    assert left==right
    if r%2==0:assert left!=0 and left!=2*right
print("Nine centered moment coefficients; wrong factor rejected on even tests")
# Use disjoint translates of the same arbitrarily small smooth bump.
# Equal difference multisets imply exactly equal intensity at every frequency.
a=[0,3,10,20];b=[0,34,76,131]
p=sorted(i+j for i in a for j in b)
q=sorted(i-j+max(b) for i in a for j in b)
assert p!=q and p!=sorted(max(q)-j for j in q)
assert min(v-u for r in (p,q) for u,v in zip(r,r[1:]))>2
diff=lambda x:Counter(i-j for i in x for j in x)
assert diff(p)==diff(q)
assert diff(p[:-1])!=diff(q)
print("Exact homometric arrangements of 16 disjoint pulses")
# Flux identity with independent raw jets (velocity, acceleration, jerk)
for v in [Q(-9,10),Q(0),Q(1,2),Q(4)]:
    for s in [-7,-1,1,7]:
        for t in range(-15,16):
            a=Q(1,abs(s)); da=-t*a**3
            direct=a*max(0,t/(1+v)-Q(3,2)*s*s/(1+v)**2)
            branch=max(0,-(da/a)/(1+v)-Q(3,2)/(1+v)**2)/a
            assert direct==branch
print("496 direct signed flux/Jacobian tests, both crossing signs")
