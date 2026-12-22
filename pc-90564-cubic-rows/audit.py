"""Independent symmetry coverage and direct overlap diagnostics. Pure Python."""
from cmath import exp,pi
from itertools import product
from math import sqrt
from random import Random
from collections import Counter
F=range(5)
rows=set(product(F, repeat=5))
nonconstant={c for c in rows if len(set(c))>1}
remaining=nonconstant.copy()
leads=set()
while remaining:
    c=next(iter(remaining))
    orbit={tuple(c[(u*x+y)%5]*w**3%5 for x in F)
           for u,y,w in product(range(1,5),F,range(1,5))}
    assert orbit<=remaining
    remaining-=orbit
    leads.add(min(r for r in orbit if r[0]==1))
sizes=Counter()
for c in leads:
    add={tuple((s+t*c[x]+u*x*c[x])%5 for x in F) for s,t,u in product(F,repeat=3)}
    sizes[len(add)]+=1
assert len(leads)==52 and sum(n*3125//k for k,n in sizes.items())==1400
assert len({tuple((s+t*x)%5 for x in F) for s,t in product(F,repeat=2)})==25
print("Orbit audit:",len(nonconstant),"nonconstant C rows,",len(leads),
      "representatives. Quadratic orbit sizes (size, count of C) =",sorted(sizes.items()))
print("Total quartics to bound:",sum(n*3125//k for k,n in sizes.items())*125)

omega=[exp(2j*pi*k/5) for k in F]
rng=Random(905640)
def direct(am):
    # am[x][z] are the physical amplitudes.
    return 25*sum(abs(sum(am[x][z]*am[(x+s)%5][(z+t)%5].conjugate()*omega[(u*x+b*z)%5]
                          for x,z in product(F,repeat=2)))**4 for s,t,u,b in product(F,repeat=4))
def diagnostic(c,a,b,p,theta):
    v=sum((w-1)**2 for w in p)/5
    phase=[[int((c[x]*z**3+a[x]*z*z+b[x]*z)%5) for z in F] for x in F]
    amp=[[sqrt(p[x])*theta[x]*omega[phase[x][z]]/5 for z in F] for x in F]
    spread=[]
    for s in F:
        g=0
        for t,h in product(F,repeat=2):
            if s==0 and t==0:continue
            total=0
            for x in F:
                y=(x+s)%5
                d=[(phase[x][z]-phase[y][(z+t)%5]+h*z)%5 for z in F]
                actual=abs(sum(omega[k] for k in d)/5)**2-0.2
                ns=Counter(min(abs(k-j),5-abs(k-j)) for i,k in enumerate(d) for j in d[:i])
                est=(4*ns[0]-ns[1]-ns[2]+(ns[1]-ns[2])*sqrt(5))/50
                assert abs(est-actual)<1e-12
                total+=p[x]*p[y]*actual
            g+=total**2
        spread.append(g)
    assert all(abs(spread[s]-spread[-s])<1e-9 for s in F)
    delta=sum(spread)+57.5*v*v-10*v
    val=direct(amp)
    assert 5*(val-49)+1e-8>=delta and delta>0.25
    # Translate and rescale the input, shear z, then add a quadratic phase.
    new=[[amp[(3*x+2)%5][(2*z+x+4)%5]*omega[(z*z+x*z)%5] for z in F] for x in F]
    assert abs(val-direct(new))<1e-8
for j in range(72):
    c,a,b=([rng.randrange(5) for _ in F] for _ in range(3))
    if len(set(c))==1:c[0]=(c[0]+1)%5
    p=[rng.random() if x<1+j%5 else 0 for x in F] if j<50 else [1]*5
    diagnostic(c,a,b,[5*w/sum(p) for w in p],[exp(6j*rng.random()) for x in F])
print("72 direct checks passed, including sparse rows, power identities, sign of the gap and Pauli relabelling.")
