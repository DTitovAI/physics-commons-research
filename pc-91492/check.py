"""Exact sign certificates for the two rows. Run with Python 3, no packages."""
from collections import defaultdict
from functools import lru_cache

class Poly(dict):
    # Monomial keys give exponents of (k, x, r), then of (w, v, u).
    def __add__(self, other):
        out = defaultdict(int, self)
        for z, a in poly(other).items():
            out[z] += a
        return Poly((z, a) for z, a in out.items() if a)
    __radd__ = __add__
    def __mul__(self, other):
        out = defaultdict(int)
        other = poly(other)
        for (i,j,h), a in self.items():
            for (s,t,b), c in other.items():
                out[i+s,j+t,h+b] += a*c
        return Poly((z,a) for z,a in out.items() if a)
    __rmul__ = __mul__
    def __neg__(self):
        return self * (-1)
    def __sub__(self, other):
        return self + (-other)
    def __rsub__(self, other):
        return other + (-self)
    def __pow__(self, n):
        assert n >= 0 and isinstance(n, int)
        return poly(1) if n == 0 else self * (self ** (n-1))

def poly(a):
    return Poly({(0,0,0):a}) if isinstance(a, int) else a

k,x,r = (Poly({t:1}) for t in [(1,0,0),(0,1,0),(0,0,1)])
p = 1-k
l, j = p+k*x, p-k*x
z = -x*(1+r*p*k)
a, b = k*(1-(1+r*p)*x), -k*(1+(1+r*p)*x)
# a = l AB, b = j UV. The three scaled derivatives are D/j, S/j, T/l.
D = z*((1+r)*j-3*b)-j*j-(2+r)*b*j+3*b*b
S = z*((1+r)*j-b)+j*j-(2+r)*b*j+b*b
T = z*((1+r)*l+3*a)+l*l-(2+r)*a*l-3*a*a
F = l*j*(D+S) + l*b*S - j*j*T
H = l*(j-b)*D + l*j*S - j*(j-b)*T
w,v,u = k,x,r

def expand(P, args):
    # Evaluate P at rational arguments, clearing each variable's
    # denominator to its actual degree in P.
    deg = tuple(map(max,zip(*P)))
    @lru_cache(None)
    def power(i,n):
        a,b = map(poly, args[i])
        return (a**n)*(b**(deg[i]-n))
    vals = sum(c*power(0,i)*power(1,t)*power(2,h)
               for (i,t,h),c in P.items())
    return deg, vals

def certify(name, P, X, R, positive):
    deg, co = expand(P, [(w,2+2*w),X,R])
    if not co or min(co.values()) <= 0:
        raise ArithmeticError('sign check failed')
    # A witness monomial only uses strictly positive variables.
    witness = next((i for i in sorted(co)
                    if all(n == 0 or ok for n,ok in zip(i,positive))),None)
    if witness is None:
        raise ArithmeticError('no strictly positive term')
    print(name, 'degrees',deg, 'positive coefficients',len(co),
          'sum',sum(co.values()),'witness',witness,co[witness])

certify('I', F, (-1,1+v), ((2+2*w)*(v+u),2+w), (True,True,False))
certify('II', H-l*j*D, (-1,1+v), ((2+2*w)*v*u,(2+w)*(1+u)), (True,True,True))
certify('III', H-(1+r*k*p*x*x)*D, (v,1+v), (u,1), (True,False,True))
print('All three exact coefficient checks passed.')
