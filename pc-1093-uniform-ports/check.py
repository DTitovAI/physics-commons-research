"""Rational majorant checks, not a mode truncation or a scattering simulator."""
from fractions import Fraction as F
from math import isqrt

def root_up(q):
    q=F(q)
    h=10**30
    return F(isqrt(q.numerator*h*h//q.denominator)+1,h)

# Bounds nondecreasing in w after scaling. Cell reduction.
a=F(1,10**6)
assert F(22,7)**2/2<5
assert F(1,49152)-a>F(1,52000)
assert F(1,2)+a*a+F(10,3)*a<=1
assert 32+4*root_up(2)*(1+4*root_up(2))*F(8,3)<140
assert 140*(4*root_up(a)+15*a)<1
assert 128*6512*a<1
assert 3*root_up(a)*128*root_up(3)<2*root_up(2)-F(1,10**20)
assert F(18,100)+4*a+a*a<F(1,4)
print('Cell contours: inner and outer perturbations below 1, disjoint intervals.')

# k(s) = 5(1+s)exp(-s/4) for positive s
assert 5*(4+16)==100 and 25*(2+8+16)<30**2
w=F(1,10**40)
r=F(1,10**20)
assert r*r==w
assert 100+1200*w*(200+3600*w)<=200
assert 3*3600<=11000
assert 2*(2*3600+6*200)*3<=10**6
# Wide sines and leakage
pi_bound=F(22,7)
delta=w**3
assert 2*pi_bound*20**2<100**2
assert 2*pi_bound*(20**2*delta+4)<80**2
assert 80**2+2*2*100<=10**4
assert 80+200*r**3<=200
assert 4*(2+delta)/(1+delta)**2-F(1,6)>1
# Bulk high residual, high contraction and correction
g=2*(10**6+3*11000+200*r)+400*w*w
assert g<3*10**6
assert (100+30)*12*(1+4000*w)<4000
assert 4000*w*(18*w+3600*r**3)<F(1,2)
zh=2*20*3*10**6
assert 3*zh+2*11000<4*10**8
assert 4000*zh+1<=5*10**11
b=3*5*10**11+2*10**4*w+8*10**10*r+400*w
assert b<10**13
assert 2*(5*10**11+200*w+100*4*10**8*w*w)<2*10**12
# rho=10^14 sqrt(w), two rows and powers
assert 2*2*b<10**14
assert 10**14*r<=F(1,10**6)
assert 2*(4*10**14+2*10**12*7)<10**16
assert 10**16*r<1
print('End estimates: contraction, trace, low equations and final threshold slack passed.')
# Independent sign and scaling check for the unperturbed matching system.
for al in (0,1,1j,1+2j):
    for ar in (0,1,1j,-1+3j):
        p,q=al+ar,1j*(al-ar)
        assert (-q-1j*p,q-1j*p)==(-2j*al,-2j*ar)
        assert (p-al,p-ar)==(ar,al)
print('Ideal two-mouth equations: 16 complex input pairs passed.')
# If a sheet residual is not small *relative to beta*, near-cutoff flux may collapse.
# Identical port impedances beta, sheet jump g times the field.
# Continuity and outgoing derivative equations give |T|^2=4 beta^2/(4 beta^2+g^2).
def power(beta,g):
    return 4*beta**2/(4*beta**2+g*g)
beta=F(1,10**12)
assert power(beta,F(1,10**16))>F(999,1000)
assert power(beta,F(1,10**8))<F(1,10**6)
assert power(beta,beta)==F(4,5)
print('Stress test: an absolutely small sheet error can still destroy the second channel.')
