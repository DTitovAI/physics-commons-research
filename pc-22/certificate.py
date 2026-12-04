"""Derive the admissible rational certificate and verify the continuous optimum."""
from fractions import Fraction as F
from pathlib import Path
import json

import sympy as sp


def run():
    x = sp.symbols('x')
    f = x**4*(1-x*x)
    den = [5+3*x-4*x**3, 5-3*x+4*x**3]
    with_sign = [sp.Poly(sp.cancel((sp.diff(f,x)*d-f*sp.diff(d,x))/x**3),x)
                 for d in den]
    # Obtain an isolating interval automatically. The explicit comparisons
    # here certify the relative position of the stationary points and the cusp.
    intervals = sp.polys.polytools.intervals(with_sign[0],eps=sp.Rational(1,10**23))
    root, = [(l,r) for (l,r),_ in intervals if 0<l and r<sp.Rational(86,100)]
    lo,hi = root
    assert with_sign[0].count_roots(0,1) == 1
    assert with_sign[1].count_roots(sp.Rational(86,100),1) == 0
    assert with_sign[0].eval(0)>0 and with_sign[0].eval(1)<0
    assert with_sign[1].eval(1)<0
    # f increasing in each positive factor separately after bounding 1-x^2.
    n_hi = hi**4*(1-lo**2)
    d_lo = 5+3*lo-4*hi**3
    optimal_lower = 1-sp.Rational(9,256)*n_hi/d_lo

    t = F(5143,9385)
    c,s = (1-t*t)/(1+t*t),2*t/(1+t*t)
    k = (5+s*abs(3-4*s*s))/8
    assert c*c+s*s==1 and max(len(str(i)) for i in (k.numerator,k.denominator))<=24
    u = 1-F(9,2048)*c*c*s**4/k
    assert sp.Rational(u.numerator,u.denominator)-optimal_lower < sp.Rational(1,10**14)
    certificate = {'axis':[str(c),str(s)],'quadratic_majorant':str(k),'split_points':['0']}
    print('rational axis',c,s,'K',k)
    print('root',float((lo+hi)/2),'objective',str(u),'gap to infimum < 1e-14')

    # Quartic term of the true best parallel-plane width near the round sphere.
    z = sp.symbols('z')
    c0,s0 = 1/sp.sqrt(3),sp.sqrt(sp.Rational(2,3))
    y = s0*z
    d = 3*c0*(y*y-s0*s0/2)
    aa,bb = 3*c0*c0*y-y**3,c0**3-3*c0*y*y
    poly = sp.Poly(2*aa**2*d**2+bb*d**3+d**4/8,z)
    moment = sum(coef*sp.binomial(k, k//2)/2**k
                 for (k,),coef in poly.terms() if k%2==0)
    assert sp.simplify(moment) == -sp.Rational(77,5184)
    print('quartic coefficient',-moment)
    return certificate


if __name__ == '__main__':
    cert=run()
    target=Path(__file__).parent/'submission'/'certificate.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(cert,indent=2)+'\n')
