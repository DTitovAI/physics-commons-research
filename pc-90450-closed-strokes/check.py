"""Supplementary checks. No stroke truncation is used to prove the bound."""
import math as m
from fractions import Fraction as Q
assert __debug__
n = 0
for s in (Q(1,20), Q(1,3), Q(1,2), Q(9,10), Q(99,100)):
    for j in range(21):
        R = (1-s*s)*j/20
        for v in [Q(i,16) for i in range(-80,81)]+[s,-s,s*s]:
            n += 1
            cost = (1-v)**2
            neg = max(-v,0)
            loss = cost-R*(1-v)+(1-s)/(1+s)*R*v-4*s*neg
            assert loss >= 0
            if j == 20:
                assert loss == (abs(v)-s)**2
            assert (loss == 0) == ((j == 0 and v == 1) or
                                    (j == 20 and abs(v) == s))
            debit = max(R*(1-v)-cost,0) if 0 < v < 1 else 0
            assert cost >= R*(1-v)+(1+s)**2*neg-debit
print("Exact pointwise comparisons and equality cases:", n)
assert Q(95,100)*3/(2*Q(56,10)) > Q(1,4)
# The no-penalty version is false pointwise for slow motion.
assert (1-Q(1,2))**2 < Q(8,9)*(1-Q(1,2))
d = .25
p = m.pi
w = lambda y: m.cosh(y)**(-3)
wp = lambda y: -3*m.tanh(y)*w(y)
N = 120
W = lambda x: m.fsum(w(x+j*d) for j in range(-N,N+1))
assert max(abs(W(i*d/128)-2*p) for i in range(129)) < 2e-12
# First test the conservative bounds on the Fourier tails.
r = m.exp(-39)
z = 4*(r/(1-r)+640*r*(1+r)/(1-r)**3)
dz = 32*p*(r/(1-r)**2+640*r*(1+4*r+r*r)/(1-r)**4)
assert z < 1e-12 and dz/(1-z) < 1e-9
print("Tail majorants for W/(2 pi) and logarithmic derivative: %.4g %.4g"%(z,dz/(1-z)))
trial = (3*p/4)*(1.5*p+4*(p/2)*.49999999999)
assert trial > 18.5055
print("Conservative lower trial %.10f, Jensen ceiling for L0 %.10f"%(trial,15*p*p/8))
# Independently sum the multiplier in physical space.
def phi(x):
    return (2*p*8/9)*w(x)/W(x)
def mass(x):
    t = W(x)
    tp = m.fsum(wp(x+j*d) for j in range(-N,N+1))
    seq = (range(-N,1) if x<=0 else range(1,N+1))
    sign = 1 if x<=0 else -1
    return sign*(2*p*8/9)/t*m.fsum(
        wp(x+j*d)-w(x+j*d)*tp/t for j in seq)
bound = .89*m.cosh(d)**3*(3+8e-9)/(1-m.exp(-3*d))
ratios = []
for i in range(-320,321):
    x = i/32
    ratios.append(mass(x)/min(w(x),w(x+d)))
assert min(ratios)>0 and max(ratios)<bound<5.6
print("Window ratio grid maximum %.8f, analytic majorant %.8f"%(max(ratios),bound))
for y in (-4,-.17,0,.75,4):
    k=128
    integral=(d/(3*k))*m.fsum(
        (1 if i in (0,k) else 4 if i%2 else 2)*mass(y-d+i*d/k)
        for i in range(k+1))
    assert abs(integral/phi(y)-1)<1e-9
print("Five sliding multiplier identities checked by quadrature.")

# Test the elapsed-time inequality on artificial level groups.
# This checks the algebra only, without claiming trajectory realizability.
groups = 0
for b in (Q(1,100), Q(3,10), Q(4,5), Q(99,100)):
    h=1/(1-Q(95,100)*(1-b))
    for slope in (3,4,7):
        # density 5.6 in minimum space is the limiting envelope
        # and the support starts at zero D, minimizing its moment.
        length = min(Q(1,4),b/slope)
        S = Q(56,10)*length
        J = S*length*slope/2
        for v in (Q(1,100),Q(1,5),Q(1,2),Q(1),Q(7,5)):
            value = h*S*(1-v)-Q(95,100)*h*h*J*(1+2*v)
            assert value <= (1-v)**2
            groups+=1
print("Exact elapsed-time group tests:",groups)

# Section 7: the missing constant comes from integrating 1/s + 1.
d=Q(1,4)
assert 3*d!=1 and 3*d+d==1
for k in range(1,50):
    s=Q(k,50)
    W=Q(1,1)/(1-s*s)
    assert W*(1/s+2+s)-W*(1+s)**2==1/s+1
# Nonconstant, two equal subintervals with reciprocals 2 and 4.
assert d*(Q(2)+4)/2==3*d and d*(Q(2)+1+4+1)/2==1
print("Section 7: 49 rational identities and the two-piece normalization passed")
