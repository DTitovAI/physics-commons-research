"""Rational certificates of scalar margins and floating-point identity tests."""
from fractions import Fraction as Q
from math import exp, factorial, pi
from cmath import exp as cexp

def log_bounds(x):
    assert x >= 1
    q = (x-1)/(x+1)
    low = 2*sum(q**(2*j+1)/(2*j+1) for j in range(40))
    return low, low+2*q**81/(81*(1-q*q))

def atan_partial(x, terms):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(terms))

def constants():
    A,b,a,t,d = map(Q, ('.64','.516','.41','.878','.0878'))
    k = A*A/4
    rank = (t*a/2)**2-k*k-2*k*d-d*d/2
    assert rank > Q('.000074')
    assert (1-t)**2*(b*b-a*a) > Q('.0382')**2
    lo, hi = Q('.5217849'), Q('.5217850')
    def derivative(y):
        return d*y/(1-y*y)-(1-t)*b
    assert derivative(lo)<0<derivative(hi)
    slack = d*log_bounds(A/b)[0]+d*log_bounds(1/(1-lo*lo))[0]/2-(1-t)*b*hi
    assert slack > Q('.000012')
    print('Cap: dimension margin > 0.000074, radial slack > 0.000012, E > 0.0382')
    p = 16*atan_partial(Q(1,5),15)-4*atan_partial(Q(1,239),4)
    assert p < Q('3.141593')
    p = Q('3.141593')
    x,a,mu = Q(41,50),Q(17,10),Q(37,20)
    # Stop on a negative term for a lower bound on exp(-x).
    e = sum((-x)**j/factorial(j) for j in range(16))
    D = x+a*log_bounds(2/(1+e))[1]
    C = log_bounds(1+a)[0]+a*log_bounds(2+2/a)[0]
    assert C-D-p/2>Q('.009')
    assert (p*mu/x)*(D+p/2)<Q('20.91')
    print('Array: error exponent margin > 0.009, F < 20.91')

def xyz(z):
    r2 = abs(z)**2
    return tuple(v/(1+r2) for v in (2*z.real,2*z.imag,1-r2))

def dot(p,q):
    return sum(a*b for a,b in zip(p,q))

def kernel(c,b,z):
    p,q,n = map(xyz,(c,b,z))
    u,v = dot(p,n),dot(q,n)
    return (2*(dot(p,q)-u*v)**2-(1-u*u)*(1-v*v))/(4*(1-u)*(1-v))

def response(c,z):
    return (c-z)*(1+c.conjugate()*z)**2/((1+abs(z)**2)*(1+abs(c)**2)*(c-z).conjugate())

def identities():
    M = 14
    roots = [cexp(2j*pi*j/M) for j in range(M)]
    grid = roots + [0j,.23-.05j,-1.47+.1j]
    # At L=8 two frequencies 8 and -6 coincide on this grid.
    assert max(abs(c**8-c**(-6)) for c in roots)<1e-12
    for z in (.23+.14j,.91-.08j,1.21+.1j,-1.42j):
        for c in grid:
            for b in grid:
                if c==b:
                    continue
                assert abs(kernel(c,b,z)-(response(c,z)*response(b,z).conjugate()).real)<1e-10
        def product(w,i,l):
            r=abs(w)
            W=(1-r**4)**2*(1-r**2)**2/(4*abs(1-w**M)**2)
            return W*w.conjugate()**i*w**l
        pairs=[(c,b,kernel(c,b,z)) for c in roots for b in roots if c!=b]
        for i in range(M-5):
            for l in range(M-5):
                actual=sum(c**(-2-i)*b**(2+l)*(1-b/c)**2*v for c,b,v in pairs)/(M*M)
                exact=(product(z,i,l)+product(1/z.conjugate(),i,l))/2
                assert abs(actual-exact)<1e-10
        # One radial polynomial with both parity-compatible modes.
        if abs(z)<1:
            W=product(z,0,0).real
            assert abs(product(-z,0,0).real-W)<1e-12
            P=sum(z**((8+m)//2)*z.conjugate()**((8-m)//2) for m in (8,-6))
            assert abs(P-abs(z)**8*sum((z/abs(z))**m for m in (8,-6)))<1e-12
    print('Floating point: real kernel, alias example and 324 off-diagonal identities passed')

if __name__=='__main__':
    assert __debug__
    constants()
    identities()
