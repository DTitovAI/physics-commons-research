"""Identify the sharp constants by elimination over Q and rational real-root isolation."""
import json
from fractions import Fraction as Q
from math import prod
import sympy as sp
import verify as geo

T, S, Y = sp.symbols("t s y")
# N = c0 + c1*t^4 + c2*s^4 + c3*t^4*s^4 + c4*t*s + c5*t^2*s^2 + c6*t^3*s^3.
NUMERATORS = {
    "C5": (11, 23, 115, 11, -4, 16, 4),
    "D5+": (10, 22, 110, 10, -8, 8, 8),
    "F20_2": (10, 24, 120, 10, -16, -4, 16),
}


def ration(x):
    return Q(int(x.p), int(x.q))


def interval_eval(poly, box):
    value = (Q(0), Q(0))
    for b in sp.Poly(poly, T).all_coeffs():
        b = ration(b)
        value = geo.plus(geo.times(value, box), (b, b))
    return value


def evaluate_mod(polynomial, s_of_t, factor):
    value = 0
    for coef in sp.Poly(polynomial, S).all_coeffs():
        value = sp.rem(value*s_of_t + coef, factor, T)
    return value


def enclose_cell(bounds, places=15):
    unit = 10**places
    a, b = bounds
    k = a.numerator*unit//a.denominator
    assert Q(k, unit) < a <= b < Q(k+1, unit)
    return [str(Q(k, unit)), str(Q(k+1, unit))]


def run(case):
    c0, c1, c2, c3, c4, c5, c6 = NUMERATORS[case]
    ts = T*S
    n = c0+c1*T**4+c2*S**4+c3*ts**4+c4*ts+c5*ts**2+c6*ts**3
    denom = (1+T*T)**2*(1+S*S)**2
    w = [(1-geo.character(case,p),p) for p in geo.PERMS if geo.character(case,p)!=1]
    for i in range(-2,3):
        for j in range(-2,3):
            assert n.subs({T:i, S:j}) == geo.direct(w, geo.REF, (i,j,-j,-i))
    a = sp.Poly((1+T*T)*sp.diff(n,T)-4*T*n, T,S).primitive()[1].as_expr()
    b = sp.Poly((1+S*S)*sp.diff(n,S)-4*S*n, T,S).primitive()[1].as_expr()
    chain = sp.subresultants(a,b,S)
    factors = sp.factor_list(sp.resultant(a,b,S))[1]
    main = [f for f,e in factors if sp.degree(f,T)==24 and e==1]
    assert len(main)==1
    f = main[0]
    # All roots of this factor lift to real or complex common zeros with s=h(t).
    linear = sp.Poly(chain[-2],S)
    assert linear.degree()==1
    h = sp.rem(-linear.nth(0)*sp.invert(linear.nth(1),f,T),f,T)
    assert evaluate_mod(a,h,f)==0 and evaluate_mod(b,h,f)==0
    value = sp.rem(evaluate_mod(n,h,f)*sp.invert(evaluate_mod(denom,h,f),f,T),f,T)
    eliminated = sp.factor_list(sp.resultant(f,Y-value,T))[1]
    assert len(eliminated)==1
    p, mult = eliminated[0]
    assert sp.degree(p,Y)==6 and mult==4
    p = sp.Poly(p,Y).primitive()[1]
    if p.LC()<0:
        p = -p
    assert p.is_irreducible

    # Lift a single isolated root into the strict-convexity box.
    center, outer, wells = geo.reference_data(case)
    near = sp.Rational(center[0].numerator,center[0].denominator)
    roots = sp.intervals(f, eps=sp.Rational(1,10**85),
                         inf=near-sp.Rational(1,1000),sup=near+sp.Rational(1,1000))
    assert len(roots)==1 and roots[0][1]==1
    tbox = tuple(map(ration,roots[0][0]))
    sbox = interval_eval(h,tbox)
    box = (tbox,sbox,geo.minus(sbox),geo.minus(tbox))
    assert geo.inside(box, outer)

    # The twenty affine images occupy twenty distinct disjoint boxes.
    occupied = set()
    for a in (1,2,3,4):
        for b in range(5):
            order = [(a*i+b)%5 for i in range(5)]
            chart,_ = geo.transport(geo.REF,[(x,x) for x in center],order)
            _,bounds = geo.transport(geo.REF,box,order,chart)
            slots = [i for i,well in enumerate(wells[chart]) if geo.inside(bounds,well)]
            assert len(slots)==1
            occupied.add((chart,slots[0]))
    assert len(occupied)==20

    valuebox = interval_eval(value,tbox)
    # Exactly one real root lies at or below a directly attainable rational value.
    upper = geo.direct(w,geo.REF,center)/geo.denominator(center)
    assert valuebox[1] < upper and p.count_roots(-sp.oo,sp.Rational(upper.numerator,upper.denominator))==1
    cbox = enclose_cell(valuebox)
    return {"case":case, "minimal_polynomial_descending":[int(x) for x in p.all_coeffs()],
            "t_factor_descending":[int(x) for x in sp.Poly(f,T).all_coeffs()],
            "sharp_root_interval":cbox,"t_interval":enclose_cell(tbox),"s_interval":enclose_cell(sbox),
            "affine_orbit_cardinality":len(occupied),"real_roots_below_witness":1,
            "value_polynomial_irreducible":bool(p.is_irreducible)}


if __name__ == "__main__":
    for case in geo.CASES:
        print(json.dumps(run(case),sort_keys=True),flush=True)
