"""Finite graph, threshold, phase, and optical test cases. Python standard library."""
from itertools import product, combinations_with_replacement
from fractions import Fraction as Q
from math import factorial,sqrt
from collections import defaultdict
from cmath import exp

orders=(2,3,4,5)
cut=24
def weight(w):return sum(h*n for h,n in zip(orders,w))
def parity(w):return sum(x for x,h in zip(w,orders) if h%2==0)%2
def words(space,limit):
    if not space:
        yield ()
        return
    for a in range(limit//space[0]+1):
        for w in words(space[1:],limit-a*space[0]):yield (a,)+w

even=[j for j,h in enumerate(orders) if h%2==0]
moves=[(i,) for i,h in enumerate(orders) if h%2]+list(combinations_with_replacement(even,2))
def features(x):return x+tuple(x[i]*x[j] for i,j in combinations_with_replacement(range(len(x)),2))
keys=set()
linear=set()
basis={}
edgecount=0
for n in range(cut+1):
    attainable={(0,)*len(orders)}
    queue=list(attainable)
    while queue:
        w=queue.pop()
        for indices in moves:
            z=list(w)
            for j in indices:z[j]+=1
            z=tuple(z)
            if weight(z)>n:continue
            x=(n-weight(w),)+w
            y=(n-weight(z),)+z
            f=tuple(b-a for a,b in zip(features(x),features(y)))
            key=min(f,tuple(-k for k in f))
            assert key not in keys
            keys.add(key)
            linear.add(f[:len(x)])
            edgecount+=1
            if z not in attainable:
                attainable.add(z)
                queue.append(z)
    expected={w for w in words(orders,n) if not parity(w)}
    assert attainable==expected
    basis[n]=attainable
assert len(linear)<edgecount
print('Energy 0 to',cut,'states',sum(map(len,basis.values())),'edges',edgecount)
print('Distinct shifts: linear',len(linear),'linear and quadratic',len(keys))

# Enumerate matrix elements directly on reachable basis configurations.
short=list(words((1,)*len(orders),3))
tests=hits=missing=0
for p,q in product(short,repeat=2):
    d=weight(p)-weight(q)
    for n in range(cut+1):
        if not 0<=n+d<=cut:continue
        allowed=False
        for w in basis[n]:
            if any(x<y for x,y in zip(w,q)):continue
            z=tuple(a-b+c for a,b,c in zip(w,q,p))
            if z in basis[n+d] and n-weight(w)==n+d-weight(z):
                allowed=True
                break
        prediction=parity(p)==parity(q) and n>=weight(q)+(min(orders[i] for i in even) if parity(q) else 0)
        assert allowed==prediction,(p,q,n)
        if not allowed and parity(p)==parity(q) and n>=weight(q):missing+=1
        hits+=int(allowed)
        tests+=1
assert missing>0
print('Word/energy tests',tests,'allowed',hits,'false permissions without spectator cost',missing)

# Physical mixed input from two complex vectors. Align the permitted matrix elements.
cases=0
for h in [2,3,4,5]:
    step=1 if h%2 else 2
    for k in range(1,5):
        shift=h*k
        def v(n):return (exp(0.13j*n**2),0.6*exp(0.27j*n))
        def rho(n,m):return sum(x*y.conjugate() for x,y in zip(v(n),v(m)))/(1.36*(cut+1))
        m={n:max(j for j in range(n//h+1) if j%step==0) for n in range(cut+1)}
        phases=[1+0j]*(cut+1)
        total=bound=0
        for n in range(cut+1-shift):
            factors=[sqrt(factorial(j+k)/factorial(j)) for j in range(n//h+1)
                     if j%step==0 and (j+k)%step==0]
            if k%step:
                assert not factors
                continue
            top=sqrt(factorial(m[n]+k)/factorial(m[n]))
            assert max(factors)==top and m[n+shift]==m[n]+k
            value=rho(n,n+shift)
            phases[n+shift]=phases[n]*value/abs(value)
            bound+=abs(value)*top
            total+=value*top*phases[n]*phases[n+shift].conjugate()
        assert abs(total-bound)<1e-10
        cases+=1
print('Single-harmonic order and phase tests',cases)
for n in range(1,301):
    p=Q(n,301)
    assert ((2*p)**2 < 2*p*(1-p)) == (p<Q(1,3))
    assert p*(1-p)>0
print('Squeezing and two-mode coherence controls passed')
# Matter parity includes the excited atom. Compare a unit and a two-unit gap.
for h in range(2,36,2):
    for gap in (1,2):
        before=(h+gap,(-1)**(h+gap))
        after=(h+gap,(-1)**1*(-1))
        assert (before==after)==(gap==2)
        if gap==2:
            assert (-1)**h*(-1)==-1
            assert (-1)**gap*(-1)==-1
print('Atom with opposite parities: two-unit gap passes, unit gap fails at all 17 even orders')
