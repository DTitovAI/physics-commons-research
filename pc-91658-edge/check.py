"""Exact auxiliary checks for the finite bound. Python >= 3.9, standard library."""
from fractions import Fraction as F
from math import factorial
from itertools import product

def exp_bounds(x, n=20):
    assert 0 <= x < n + 2
    lo = sum(x**i / factorial(i) for i in range(n + 1))
    hi = lo + x**(n+1) / factorial(n+1) / (1 - x/(n+2))
    return lo, hi

def atan(x, n=9):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))

p = 16*atan(F(1,5),10)-4*atan(F(1,239),9)
P = 16*atan(F(1,5),9)-4*atan(F(1,239),10)
assert F('3.14') < p < P < F('3.142') and P**2/6 < F('1.645')
a = 2*sum(F(1,3)**(2*j+1)/(2*j+1) for j in range(8))
assert F('0.69314') < a and exp_bounds(F(7,10))[0]>2
assert sum(F(1,i) for i in range(1,1025))-10*a<F('.578')
d=F(13,200)
assert F('.69314')-F('.578')-d/(1-d)*F('1.645')>F('.0006')
s=F(87,200)
assert 1+s/(s-F(1,4))/2<3
assert 12*F(1,2**27)+F(1,2**111)<F(1,10**7)
assert 20*113*2**168 < 2**180
assert F('.0006')/20>2*F(1,10**7)+F(1,2**76)
assert exp_bounds(F(2))[1]<8 and 2*P<9
for c,j in [(s*(s-1),2*s-1),(s*(s-1)*(s-2),3*s*s-6*s+2)]:
    assert abs(c)<=1 and abs(j)<=1
print('Gaussian derivative, smoothing and replacement margins: OK')
assert F(3,16)/exp_bounds(F('3.56'))[1] > F('.004')
assert p*2*F('.004')/12 > F('.002')
b=exp_bounds(p/4)[0]
assert 48/b/((p/2)*(1-1/b**2)) < 20
c=F('.49')
assert 1/(2*c**2)<F('2.1') and P<F('1.78')**2 and 3*F('1.78')/(8*c**2*F('.7'))<4
assert F('.17')*(8*F('2.1')+20*4*F(1,2**255))<4
assert F(1,6)+F(1,2*1025)<F('.17')
assert F(1025,2**511)<F('.02') and 8*1026<2**1024
assert F(2,513)<d*a and F(1,513)<a/2
assert 511*d>33 and F(4*1026**2,2**33)+F(48*1026,2**256)<F('.001')
print('Spectral cells and all-size bound starting at 2^512: OK')
for ell in list(range(7,41))+[1024]:
    q=ell+1
    a0=F(8*q,2**ell)
    assert 0<a0<1 and F(1,2**ell)==a0/(8*q)
    for j in range(1,ell):
        k=2+j
        D=2**(j-1)*a0
        assert 0<D<=2*k<=4*(k-1)
        assert (2*k-D)**2<=4*(k*k-D)
        assert k*k-D+1-(2*k-D)==(k-1)**2
        assert k*k-D+1+(2*k-D)==(k+1)**2-2*D
    assert (k+1)**2-2*D==(q-1)**2
print('Branch recursion verified at 35 depths including 1024')
for n in range(0,12):
    paths=list(product((-1,1),repeat=n))
    for k in range(1,6):
        # Cosine multiplier under the signed-step operator.
        for r in range(4):
            assert sum((-1)**(k*(r+sum(path))%2) for path in paths)==len(paths)*(-1)**(k*(n+r)%2)
print('Signed-shift parity tests: OK')
