"""Exact field identities, polynomial positivity, and isolating intervals (SymPy)."""
import json
from math import comb
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
a = sp.Rational(3168, 20857)
m, d = 1+a, 1+2*a
u, r = sp.symbols("u r", real=True)


def power(u, r):
    return a*(1-u)*(1+r)*(1-r)**2 + u*(r*(d+r)**2 + (1+d*r)**2)


def electric_factor(u, r):
    return m*u*((1+r)**2 + 4*a*r) + a*(1-r)**2


def norm2(vec):
    return sum(z*sp.conjugate(z) for z in vec)


def field_identities():
    c, s, k, K, l, t = sp.symbols("c s k K l t", real=True)
    phase = l + sp.I*t
    # Monic generators with pairwise coprime leading monomials in this order.
    variables = (s,l,K,k,c,t,r)
    relations = (s**2+c**2-1, l**2+t**2-r, K**2-m, k**2-a)

    def zero(expr):
        real, imag = sp.expand(expr).as_real_imag()
        for component in (real, imag):
            rem = sp.reduced(component, relations, *variables)[1]
            assert rem == 0, rem

    def fields(U, h, V, v):
        return ((-s*h+sp.I*k*c*V, c*U+sp.I*k*s*v, -K*V),
                (-s*v-sp.I*k*c*U, c*V-sp.I*k*s*h, K*U))

    U = k*s*(1-r)
    h, V, v = -sp.I*phase*c*(d+r), -phase*U, sp.I*c*(1+d*r)
    E, G = fields(U, h, V, v)
    for e, g in zip(E, G):
        zero(e - phase*sp.conjugate(g))
    zero(norm2((U,h,V,v)) - power(c*c,r))
    zero(norm2(E) - r*s*s*m*electric_factor(c*c,r))
    diff = sp.re(sp.conjugate(U)*h + d*sp.conjugate(V)*v)
    zero(diff + 4*k**3*c*s*m*r*(1-r)*t)
    # Magnetic node, using the same Maxwell expressions.
    E, G = fields(0, -2*sp.I*c, 2*k*s, 0)
    for g in G:
        zero(g)
    zero(norm2(E) - 4*s*s*m*(a+m*c*c))


def transformed_monomials(degree, lo, hi):
    # For a bounded interval, t^i becomes (lo+hi*v)^i (1+v)^(degree-i).
    # For [lo,infinity), use t=lo+v.
    lo = sp.Rational(lo)
    hi = None if hi is None else sp.Rational(hi)
    out = []
    for i in range(degree+1):
        arr = [0]*(degree+1)
        for j in range(i+1):
            value = comb(i,j)*lo**(i-j)
            if hi is None:
                arr[j] += value
            else:
                for k in range(degree-i+1):
                    arr[j+k] += value*hi**j*comb(degree-i,k)
        out.append([(j,v) for j,v in enumerate(arr) if v])
    return out


def positivity():
    D = power(u, r)
    W = electric_factor(u, r)**2 + 16*a**3*r*(1-r)**2
    small = 4*D**2 - 16*u*(1-u)**2*m**2*r**2*W
    large = (a+m*u)**2*D**2 - (a+(1-a)*u)**2*r**2*W
    pivot = sp.Rational(1,16)
    reports = []
    for expr, interval in ((small,(0,pivot)), (large,(pivot,1))):
        poly = sp.Poly(expr,u,r)
        X = transformed_monomials(poly.degree(u), *interval)
        for rlo, rhi in ((0,1), (1,None)):
            Y = transformed_monomials(poly.degree(r), rlo, rhi)
            coeff = {}
            for (i,j), base in poly.terms():
                for a1,v in X[i]:
                    for b1,w in Y[j]:
                        key = a1, b1
                        coeff[key] = coeff.get(key,0) + base*v*w
            assert coeff and all(z >= 0 for z in coeff.values())
            reports.append({"u":[str(x) for x in interval], "r":[str(rlo),str(rhi or "infinity")],
                            "grid_coefficients":len(X)*len(Y),
                            "positive_coefficients":sum(1 for z in coeff.values() if z > 0)})
    return reports


def node(c):
    return 4*m*c*(1-c*c)*(a+m*c*c)/(a+(1-a)*c*c)


def optimum():
    c = sp.symbols("c", real=True)
    cubic = -1274934675*u**3-11616527*u**2+142186176*u+10036224
    derivative = sp.factor(sp.diff(node(c),c)*(a+(1-a)*c**2)**2 / (4*m))
    assert sp.cancel(derivative/cubic.subs(u,c*c)) == sp.Rational(1,20857**2)
    assert node(sp.Rational(3,5)) > 2 and 2*a < 2
    assert cubic.subs(u,0)>0>cubic.subs(u,1)
    lo, hi = sp.Integer(0), sp.Integer(1)
    for _ in range(110):
        mid = (hi+lo)/2
        if cubic.subs(u,mid**2) > 0:
            lo = mid
        else:
            hi = mid
    # Interval arithmetic using the sign and monotonicity of each positive factor.
    lower = 4*m*lo*(1-hi**2)*(a+m*lo**2)/(a+(1-a)*hi**2)
    upper = 4*m*hi*(1-lo**2)*(a+m*hi**2)/(a+(1-a)*lo**2)
    scale = 10**17
    bounds = [sp.floor(lower*scale), sp.ceiling(upper*scale)]
    assert bounds[1]-bounds[0] <= 2
    beams = json.loads((HERE / "submission/beams.json").read_text())["beams"]
    assert len(beams)==2
    c0,s0 = map(sp.Rational,beams[0]["direction"])
    assert c0*c0+s0*s0 == 1 and c0 > 0 and s0>0
    for beam,sign in zip(beams,(1,-1)):
        assert list(map(sp.Rational,beam["direction"])) == [c0,sign*s0]
        assert list(map(sp.Rational,beam["te"])) == [0,0,-sign*c0,0]
        assert list(map(sp.Rational,beam["tm"])) == [0,s0,0,0]
    achieved = node(c0)
    baseline = 2*a
    assert 0 < lower-achieved < upper-achieved < sp.Rational(1,10**13)
    def decimal(integer):
        return f"{int(integer)//scale}.{int(integer)%scale:017d}"
    return {"optimum_interval":[decimal(v) for v in bounds], "witness":str(achieved),
            "baseline":str(baseline), "improvement_factor":float(achieved/baseline),
            "witness_deficit_less_than":"1e-13"}


if __name__ == "__main__":
    field_identities()
    print(json.dumps({"exact_field_identities":True, "positivity":positivity(), **optimum()},indent=2))
