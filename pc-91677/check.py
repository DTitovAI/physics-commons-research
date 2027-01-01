"""Exact certificate at c=1. Standard Python >=3.9, no optimization software."""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from pathlib import Path
import json

def finite_check():
    # Compare against the character sum itself, using doubled spins.
    count = 0
    for k in range(1,17):
        for n in range(1,25):
            total = 0
            for j in range(n%2,n+1,2):
                b = (n-j)//2
                mult = comb(n,b) - (comb(n,b-1) if b else 0)
                total += (j+1)*mult
                for h in range((n+k)%2,n+k+1,2):
                    dim = sum(l+1 for l in range(k%2,k+1,2)
                              if abs(l-j)<=h<=l+j and (l+j-h)%2==0)
                    assert 4*dim == max(0,min(4*(j+1)*(h+1),(k+2)**2-(j-h)**2))
                    count += 1
            assert total == 2**n
    print('Finite sector identities checked',count)

# Rational enclosures via alternating series.
def atan_bounds(k):
    a = sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(18))
    return a,a+F(1,37*k**37)
a,b = atan_bounds(5)
d,e = atan_bounds(239)
pl,pu = 16*a-4*e,16*b-4*d
assert 3 < pl < pu < 4

def zero_test(x):
    # Bounds on sin(x)-x*cos(x) via the two Taylor polynomials of degree 40.
    p = sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(20))
    q = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(21))
    err = (1+x)*x**41/factorial(41)
    return p-x*q-err,p-x*q+err

l,r = F(4493409,10**6),F(4493410,10**6)
assert zero_test(l)[0]>0 and zero_test(r)[1]<0
S = 10**42

def sqrt_floor(x):
    return isqrt(x.numerator*S*S//x.denominator)

def dual():
    # Odd Taylor truncation of exp(-r^2/4) underestimates it.
    E = sum((-r*r/4)**i/factorial(i) for i in range(56))
    t = F(63,1000)
    return (1-t*E+t*t/(l*l*(1-t/4)))*S/(6*sqrt_floor(pl))

def lower(m=2000):
    assert m%20==0
    W = json.loads(Path(__file__).with_name('weights.json').read_text())
    assert len(W)==121 and all(type(w)==int and w>=0 for w in W)
    tot = sum(W)
    assert tot>0
    pts = [(j*(m//20),w) for j,w in enumerate(W) if j]
    # exp(-1/(2 m^2)) from below. Products of scaled numbers round down.
    z = F(1,2*m*m)
    a = int(S*sum((-z)**j/factorial(j) for j in range(10)))
    assert 0<a<S
    def expminus(n):
        ans,base = S,a
        while n:
            if n&1:
                ans=ans*base//S
            base=base*base//S
            n//=2
        return ans
    prev = acc = 0
    for i in range(1,6*m+1):
        u = 0
        for j,w in pts:
            num = m*m-(i-j)**2
            if num>0:
                den=4*i*j
                u+=w*(S if num>=den else S*num//den)
        # Endpoints of each bin. At x=1 the central atom has two limits.
        def value(num):
            sq=isqrt(S*num//tot)
            return i*i*expminus(i*i)*sq//(m*m*S)
        left=value(u+(W[0]*S if i<=m else 0))
        acc+=isqrt(left*prev)
        prev=value(u) if i==m else left
    return F(2,1)/pu*F(acc,m*S)**2

finite_check()
lo,hi=lower(),dual()
assert 0<lo<hi<1
unit=10**10
L=int(unit*lo)
H=-((-unit*hi)//1)
print('c=1, lower and upper numerators over 10^10',L,H)
assert H-L<20000
