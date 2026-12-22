"""Independent direct Pauli sum. Numerical diagnostic, not a proof."""
from cmath import exp, pi
from random import Random
r=Random(90564)
R=[exp(2j*pi*j/5) for j in range(5)]
F=range(5)
def test(p,a,b,c,d,exact=False):
    psi={(x,z):p[x]**.5/5*R[(a[x]*z*z+b[x]*z+c*z**3)%5]*d[x] for x in F for z in F}
    val=25*sum(abs(sum(f*psi[(x+s)%5,(z+t)%5].conjugate()*R[(u*x+k*z)%5] for (x,z),f in psi.items()))**4 for s in F for t in F for u in F for k in F)
    v=sum((x-1)**2 for x in p)/5
    bound=49+(v*(4-8*v**.5+49*v/4) if c else 2*v+7*v*v+4*v**3)
    assert val>=bound-1e-8
    if exact: assert abs(val-49)<1e-9
for C in F:
 for j in range(16):
    p=[r.random() if (i<1+j%5) else 0 for i in F]
    test([5*z/sum(p) for z in p],[r.randrange(5) for _ in F],[r.randrange(5) for _ in F],C,[exp(6j*r.random()) for _ in F])
 test([1]*5,[0]*5,[0]*5,C,[1]*5)
# trace((1+k*sqrt2)*(x+sqrt2*z)^3)
for k in (0,1):
 test([1]*5,[12*x for x in F],[12*k*x*x for x in F],8*k,[R[2*x**3%5] for x in F],True)
print("Direct Pauli sums passed: 80 variable supports, 5 coincident-row cases, 2 trace cubics at equality.")
