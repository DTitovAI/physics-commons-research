"""Full finite Fock-space tests and interval arithmetic for the exponent comparison."""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import factorial, isqrt, prod, sqrt
import json
import numpy as np
import verify


@cache
def pair_element(h, r, t, rp, tp):
    """Extract a coefficient of the four-variable coherent-state kernel."""
    f,u,v,z = map(float,h)
    answer = 0.0
    for a in range(min(r,rp)+1):
        left, right = r-a, rp-a
        b = t-left
        if b < 0 or b+right != tp:
            continue
        answer += (u**a*v**b*z**(left+right)) / prod(factorial(i) for i in (a,b,left,right))
    return f*answer*sqrt(prod(factorial(i) for i in (r,t,rp,tp)))


def full_fock(m,r,i):
    def occupations(cap):
        return [x for x in product(range(cap+1),repeat=m) if sum(x)<=cap]
    basis = list(product(occupations(r),occupations(i)))
    def entry(row,col):
        indices = list(zip(row[0],row[1],col[0],col[1]))
        return prod(pair_element(verify.H1,*k) for k in indices) - prod(pair_element(verify.H0,*k) for k in indices)
    full = np.array([[entry(row,col) for col in basis] for row in basis])
    reduced = []
    for p in range(r+1):
        for q in range(i+1):
            g = verify.multiplicity(m,p,q)
            if g:
                T = np.array(verify.block(m,r,i,p,q), dtype=float) / (verify.SCALE*g)
                reduced.extend(np.repeat(np.linalg.eigvalsh(T),g))
    error = np.max(abs(np.linalg.eigvalsh(full) - np.sort(reduced)))
    assert error < 1e-13
    return {"copies":m,"return_cutoff":r,"idler_cutoff":i,"full_dimension":len(basis),
            "all_eigenvalues_agree_within":1e-13}


@dataclass(frozen=True)
class Box:
    lo: F
    hi: F

    def __add__(self,other):
        y = box(other)
        return Box(self.lo+y.lo,self.hi+y.hi)
    __radd__ = __add__

    def __sub__(self,other):
        y = box(other)
        return Box(self.lo-y.hi,self.hi-y.lo)

    def __rsub__(self,other):
        return box(other)-self

    def __mul__(self,other):
        y = box(other)
        corners = (self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        return Box(min(corners),max(corners))
    __rmul__ = __mul__

    def __truediv__(self,other):
        y = box(other)
        assert y.lo > 0
        return self*Box(1/y.hi,1/y.lo)

    def sqrt(self):
        scale = 1 << 100
        def floor_root(x):
            return isqrt(x.numerator*scale*scale//x.denominator)
        assert self.lo >= 0
        return Box(F(floor_root(self.lo),scale),F(floor_root(self.hi)+1,scale))


def box(x):
    return x if isinstance(x,Box) else Box(F(x),F(x))


def exponents():
    a0, a, b, c = map(box,(4,4+F(1,256),F(13,320),F(33,640)))
    size = ((a+b+1)*(a+b+1)-4*c*c).sqrt()
    x = (size+a-b-1)/2
    y = (size-a+b-1)/2
    def g(n):
        return (n+1).sqrt()+n.sqrt()
    def nroot(n):
        return n+(n*(n+1)).sqrt()
    v = nroot(x)+nroot(y)+1
    thermal_shift = v*((a+b+1)/size-1)/2
    a1, b1, c1 = nroot(x)+thermal_shift, nroot(y)+thermal_shift, v*c/size
    overlap = g(a0)*g(b)*g(x)*g(y)/((1+nroot(a0)+a1)*(1+nroot(b)+b1)-c1*c1)
    conservative_gain = 4096*(1-overlap)
    assert conservative_gain.lo > F(15149,10000)
    # P_coherent >= 1/2 - 1/(32 sqrt(pi)), using pi > 3.14.
    classical = box(F(1,2))-box(1)/(32*box(F(314,100)).sqrt())
    assert classical.lo > F(48236,100000)
    return {"half_overlap":[verify.outward(overlap.lo,14),verify.outward(overlap.hi,14,True)],
            "quantum_to_coherent_exponent_ratio_lower":verify.outward(conservative_gain.lo,8),
            "coherent_four_pair_error_strictly_above":"0.48236"}


if __name__ == "__main__":
    tests = [full_fock(*args) for args in ((1,5,4),(2,4,3),(3,3,2))]
    print(json.dumps({"direct_tensor_comparisons":tests,"bounds":exponents()},indent=2))
