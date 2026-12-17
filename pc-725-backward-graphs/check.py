"""Deterministic tests of the moment comparison and the backward signs."""
from fractions import Fraction as F
import random
from math import sqrt, exp
import numpy as np

rng = random.Random(1729)
vals = (1, 2, 4, 5, 8, 9, 10, 13, 16)
for _ in range(400):
    i = rng.randrange(len(vals)-1)
    level = vals[i]
    mu = F(vals[i+1]+level, 2) if i else rng.choice((F(1,3), F(1), F(3,2)))
    nu = F(rng.randrange(1,11),7)
    u = [F(rng.randrange(-5,6), 9) for _ in vals]
    f = [F(rng.randrange(-7,8), 6) for _ in vals]
    C = sum((k-level)/(k-mu)*g*g for k,g in zip(vals,f) if k!=level)/(4*nu**2*mu)
    def residue(w):
        a = [nu*k*v-g for k,v,g in zip(vals,w,f)]
        Z = sum((k-level)*v*v for k,v in zip(vals,w))
        dZ = 2*sum((k-level)*v*b for k,v,b in zip(vals,w,a))
        return dZ-2*nu*mu*(Z-C)
    assert residue(u) >= 0
    assert residue([g/(2*nu*(k-mu)) if k!=level else 0 for k,g in zip(vals,f)]) == 0
    y = sum(z*z for z in u)
    D = sum(k*z*z for z,k in zip(u,vals))/y
    U = sum(k*k*z*z for z,k in zip(u,vals))/y
    b = sum(z*z for z,k in zip(u,vals) if k>level)/y
    assert max(0,D-level)**2 <= b*U
    assert 1 >= b*(F(3,2)-F(9,4)*max(b-F(2,3),0))
    assert U/D**2-F(3,2)+3*level/D+F(9,4)*max(b-F(2,3),0)>=0
print("exact rational tests of (5), square saturation and tail estimates: 400 passed")

# An actual solenoidal periodic field, no aliasing of tested polynomials.
r = np.random.default_rng(230)
m = 48
x,z = np.meshgrid(2*np.pi*np.arange(m)/m,2*np.pi*np.arange(m)/m,indexing='ij')
k,l = np.meshgrid(np.fft.fftfreq(m)*m,np.fft.fftfreq(m)*m,indexing='ij')
def op(a,mul):
    return np.fft.ifft2(np.fft.fft2(a)*mul).real
def field():
    psi = sum(r.uniform(-.4,.4)*np.sin(i*x+j*z+r.uniform(-1,1)) for i in range(5) for j in range(-4,5))
    return np.array([-op(psi,1j*l),op(psi,1j*k)])
def dot(a,b):
    return (a*b).sum(axis=0).mean()
nu = .03
err = 0
for _ in range(12):
    u,f = field(),field()
    conv = u[0]*op(u,1j*k)+u[1]*op(u,1j*l)
    Au = op(u,k*k+l*l)
    # A pressure projection drops out against solenoidal tests.
    ut = nu*Au+conv-f
    y = dot(u,u)
    D = dot(u,Au)/y
    U = dot(Au,Au)/y
    lhs = 2*dot(Au-D*u,ut)/y
    rhs = 2*nu*(U-D**2)-2*dot(Au-D*u,f)/y
    err = max(err,abs(lhs-rhs),abs(dot(u,conv)),abs(dot(Au,conv)))
assert err < 1e-8
print("12 Fourier fields, two cancellations and backward quotient derivative: passed")

for b in [0.5, 2/3, .8]:
    h = 10**9
    D = 1-b+b*h
    V = b*(1-b)*(h-1)**2
    assert abs(V/D**2-(1/b-1))<1e-7
    print("tail",round(b,6),"limiting logarithmic slope",round(1/b-1,6))
h=.003
eta=0.0005
assert 1.5+eta < (1.5-eta)*exp(h/2)
print("small fixed log-energy shift separates bands at a limiting square-root law: passed")
