"""Exact arithmetic controls for the field budgets. No random input."""
from fractions import Fraction as Q
from math import factorial
assert __debug__

# Integrate the pulse polynomials at duration one.
def square_integral(p):
    return sum(Q(u*v,i+j+1) for i,u in enumerate(p) for j,v in enumerate(p))
assert square_integral([0,6,-6]) == Q(6,5)
assert square_integral([6,-12]) == 12
def duration(h,j,beta=4):
    return Q(beta,beta-j)/h**j
h=Q(9,10)
I2=Q(3,5)*duration(h,1)
D2=10*duration(h,3)/duration(h,1)
assert I2==Q(8,9) and D2==Q(1000,27)

# Strict outward estimates in (6)-(9), limiting time averages.
w,r,nu,l=10000,1000,Q(1,1000),Q(1,100000)
Ilo,Dhi=Q(9,10),Q(61,10)
assert Ilo**2<I2<1 and D2<Dhi**2
# e^500 > 501
B=4
assert (B-2/(1-Q(1,501)))**2>3 and B>2/(1-Q(1,501))
bhi=10050
assert w*w+r*r<bhi*bhi
Rhi=Q(401,10**6)
assert 6*l*l*(B**2+3*Q(B,w))**2 < Rhi**2
delta=Q(11,1000)
assert (Dhi+nu+bhi*Rhi/Ilo)/r < delta
c1,c2=Q(995,1000),Q(9999,10000)
assert w*w>c1**2*(w*w+r*r)
assert r*r>c2**2*(r*r+D2)
lower=c2*c1*(c1-delta)
assert lower>Q(97,100)
print('nonlinear liminf strictly above',lower,'=',float(lower))

# Positive control at a different scale for finite narrow pulses.
w,r,sigma,l,h=1,Q(1,10),1,Q(3,1000),Q(1,100)
assert Q(17321,10000)**2>3
a=nu+Q(17321,10000)*l*sigma
assert w*w>c1**2*(w*w+r*r)
term=c1-a/r-h*w/2
assert term>0 and term**2/2>Q(43,100)
Tbound=Q(1001,1000)
assert Tbound**2>w**2+3*l*l*sigma*sigma+nu**2
denom=1-h*(r+Tbound)
assert denom>0
hi=w*w/(2*(w*w+r*r)*denom)
assert hi<Q(501,1000)
print('weak finite narrow pulse bounds',float(term**2/2),float(hi))
# Normalized power fraction. Optimal Cauchy bound using n E^2, not D E^2.
assert Q(2,40+2)==Q(1,21)
kappa=Q('0.05')/640
assert 2*kappa/(1+2*kappa)==Q(1,6401)
# Fourier convolution check of integral (E^2 dE/dx)=0 on a periodic slab.
for n in (1,2,5,17):
    coeff={k:complex(k+1,2-k) for k in range(1,n+1)}
    coeff.update({-k:v.conjugate() for k,v in coeff.copy().items()})
    terms=[1j*i*a*b*coeff.get(-i-j,0) for i,a in coeff.items() for j,b in coeff.items()]
    assert sum(terms)==0
    if n>1: assert any(z.real!=0 for z in terms)
# Negative control: the transverse field does not satisfy this scalar chain rule.
# E1=sin(x), E2=cos(x)+cos(2x), so mean(E1' E2^2)=1/2.
assert sum(Q(1,8) for i in (-1,1) for j in (-2,-1,1,2) if -i-j in (-2,-1,1,2))==Q(1,2)
print('power fraction thresholds 1/21 and 1/6401 OK')
# Rapid response, ages.md. Exponential age weights use only Laplace
# transforms E exp(-s*tau)=1/(1+s), E tau exp(-s*tau)=1/(1+s)^2.
assert 9**2>Q(9,4)*2**5  # Gaussian moment remainder in (A4)
for s in (Q(1,10000),Q(1,100),Q(1,10),Q(1),Q(7)):
    b=(1-1/(1+s))/s
    b2=(1-2/(1+s)+1/(1+2*s))/s**2
    age=(1-1/(1+s)**2)/s
    assert b==1/(1+s) and b2==2/((1+s)*(1+2*s))
    assert age==(1+b)/(1+s)
    gain=age**2/(2*b2)
    assert gain==1-s*s*(3+2*s)/(4*(1+s)**3)
    assert Q(1,2)<gain<1
for alpha in (Q(1,20),Q(1),Q(10),Q(100)):
    c=1/(1+alpha**2)
    assert c*c+alpha**2*c*c==c
    assert alpha**2*c<1
    if alpha==10:
        assert alpha**2*c==Q(100,101)
print('finite age weights, stress constant and power split OK')
