"""Exact reflectance envelope of the seven-cell PC-5024 slab. Requires SymPy."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, lcm
import json

from sympy import I, Poly, ZZ, conjugate, symbols
from sympy.polys.domains import ZZ_I

b = symbols("b", real=True)
gauss = ZZ_I
order = [120, 60, 56, 28, 14, 7, 99]
brackets = [(F(a, 100), F(c, 100)) for a, c in
            [(284, 286), (320, 322), (352, 354), (417, 419), (428, 430), (517, 519)]]

def modulus_squared(p):
    conjugated = Poly.from_list([conjugate(c) for c in p.all_coeffs()], b, domain=gauss)
    return (p * conjugated).set_domain(ZZ)

def reflectance(mask):
    # Suffix determinants of 325 times the seven-by-seven Maxwell matrix.
    curr, after = Poly(1, b, domain=gauss), Poly(0, b, domain=gauss)
    for j in reversed(range(7)):
        medium = b if mask & (1 << j) else 1
        diagonal = 650 - 20 * medium - I
        if j in (0, 6):
            diagonal -= 315 + 80 * I
        curr, after = Poly(diagonal, b, domain=gauss) * curr - 325**2 * after, curr
    return modulus_squared(after.mul_ground(-160 * I) - curr), modulus_squared(curr)

@lru_cache(maxsize=None)
def change_matrix(d, left, right):
    # Coefficients of (1+y)^d D^d p((L+R*y)/(D*(1+y))).
    den = lcm(left.denominator, right.denominator)
    lo, hi = int(left * den), int(right * den)
    return [[den**(d-k) * sum(comb(k, h) * lo**(k-h) * hi**h * comb(d-k, j-h)
             for h in range(max(0, j-d+k), min(k, j)+1))
             for k in range(d+1)] for j in range(d+1)]

def positive(coeffs, left, right, depth=0):
    mat = change_matrix(len(coeffs)-1, left, right)
    if all(sum(a*v for a, v in zip(row, coeffs)) > 0 for row in mat):
        return 1
    if depth >= 18:
        raise ArithmeticError(f"Strict positivity unproved in [{left},{right}].")
    mid = (left + right)/2
    return positive(coeffs, left, mid, depth+1) + positive(coeffs, mid, right, depth+1)

def ascending(p):
    return tuple(int(i) for i in reversed(p.primitive()[1].all_coeffs()))

def sign_at(coeffs, x):
    den = x.denominator
    numerator = sum(c*x.numerator**i*den**(len(coeffs)-1-i) for i,c in enumerate(coeffs))
    return (numerator > 0) - (numerator < 0)

def isolate(p, left, right):
    coeff = ascending(p)
    assert sign_at(coeff,left) == 1 and sign_at(coeff,right) == -1
    assert positive(ascending(-p.diff()), left, right)
    while right-left > F(1,10**12):
        middle = (left+right)/2
        sign = sign_at(coeff, middle)
        if not sign:
            return [middle,middle]
        if sign > 0:
            left = middle
        else:
            right = middle
    return [left,right]

def run():
    response = [reflectance(mask) for mask in range(128)]
    @lru_cache(maxsize=None)
    def difference(first, second):
        a, q = response[first]; c, d = response[second]
        return a*d-c*q
    checks, certificates = 0, 0
    def dominates(winner, rivals, left, right):
        nonlocal checks, certificates
        for other in rivals:
            if other != winner:
                certificates += positive(ascending(difference(winner, other)), left, right)
                checks += 1
    narrow = [isolate(difference(first, second), lo, hi)
              for (lo,hi),first,second in zip(brackets,order,order[1:])]
    cuts = [(F(2),F(2)),*narrow,(F(6),F(6))]
    for i,winner in enumerate(order):
        dominates(winner, range(128), cuts[i][1], cuts[i+1][0])
    roots = []
    for (left,right), first, second in zip(narrow, order, order[1:]):
        rivals = set(range(128))-{first,second}
        for w in (first,second):
            dominates(w, rivals, left, right)
        p = difference(first,second)
        lo,hi = isolate(p, left, right)
        roots.append({"from_mask": first, "to_mask": second, "root_interval": [str(lo),str(hi)],
                      "approximation": round(float((lo+hi)/2),11),
                      "difference_polynomial_ascending": [str(v) for v in ascending(p)]})
    for i,winner in enumerate(order):
        a,d = response[winner]
        derivative = ascending(a.diff()*d-a*d.diff())
        assert positive(derivative,cuts[i][0],cuts[i+1][1])
    a,d = response[order[-1]]
    maximum = a.eval(6)/d.eval(6)
    return {"maximizing_masks_in_order": order, "physical_designs": 128,
            "strictly_increasing_segments": len(order), "global_maximum": str(maximum),
            "strict_comparisons": checks, "positive_coefficient_intervals": certificates,
            "switches": roots}

if __name__ == "__main__":
    report=run()
    print(json.dumps(report, indent=2))
