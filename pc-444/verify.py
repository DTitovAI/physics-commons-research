"""Exact spectra, observable identities, and rational enclosures of both algebraic limits."""
from fractions import Fraction as Q
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
S = Q(3, 5)
FLOOR = Q(1, 20)
REFERENCE = [(Q(1, 5), Q(1, 2)), (Q(6, 5), Q(1, 2))]


def observables(poles):
    return (sum(d for r, d in poles), sum(d/r for r, d in poles),
            sum(d*r/(r*r+S*S) for r, d in poles), sum(d*S/(r*r+S*S) for r, d in poles))


def moments(poles):
    return tuple(sum(d*r**k/(r*(r*r+S*S)) for r, d in poles) for k in range(4))


m0, m1, m2, m3 = moments(REFERENCE)
det = m0*m2-m1*m1


def quadrature(x, z):
    y = (m3-(x+z)*m2+x*z*m1)/(m2-(x+z)*m1+x*z*m0)
    nodes = (x, y, z)
    result = []
    for k, e in enumerate(nodes):
        i, j = nodes[(k+1) % 3], nodes[(k+2) % 3]
        w = (m2-(i+j)*m1+i*j*m0)/((e-i)*(e-j))
        result.append((e, w*e*(e*e+S*S)))
    assert moments(result) == (m0, m1, m2, m3)
    assert observables(result) == observables(REFERENCE)
    return result


def polynomial(x):
    return ((3125*x-700)*x+1455)*x-63


def cap_polynomial(x):
    return ((28675*x-15020)*x+13827)*x-774


def root_interval(p, lower, upper):
    assert p(lower) < 0 < p(upper)
    for _ in range(48):
        mid = (lower+upper)/2
        if p(mid) < 0:
            lower = mid
        else:
            upper = mid
    assert p(lower) < 0 < p(upper)
    return lower, upper


def check_other_weights(lo, hi, cap):
    # Bound all limiting or extremal three-node weights over a rational interval containing the root.
    if cap is None:
        y_lo = (m2-hi*m1)/(m1-lo*m0)
        y_hi = (m2-lo*m1)/(m1-hi*m0)
        w_lo = m0-det/(m2-2*m1*hi+m0*lo**2)
        w_hi = m0-det/(m2-2*m1*lo+m0*hi**2)
    else:
        def K(x):
            return (x+cap)*m1-m2-x*cap*m0
        def N(x):
            return (x+cap)*m2-m3-x*cap*m1
        k_lo, k_hi = sorted((K(lo), K(hi)))
        n_lo, n_hi = sorted((N(lo), N(hi)))
        assert k_lo > 0 and n_lo > 0
        y_lo, y_hi = n_lo/k_hi, n_hi/k_lo
        assert hi < y_lo <= y_hi < cap
        w_lo = k_lo/((y_hi-lo)*(cap-y_lo))
        w_hi = k_hi/((y_lo-hi)*(cap-y_hi))
    assert hi < y_lo <= y_hi and w_lo > 0
    d_lo, d_hi = w_lo*y_lo*(y_lo*y_lo+S*S), w_hi*y_hi*(y_hi*y_hi+S*S)
    assert FLOOR < d_lo <= d_hi < 1-2*FLOOR
    return [float(d_lo), float(d_hi)]


def main():
    raw = json.loads((HERE/"submission/spectrum.json").read_bytes())["channels"]
    for row in raw:
        assert all(len(part) <= 12 for value in row for part in value.split("/"))
    poles = [(Q(r), Q(d)) for r, d in raw]
    assert 2 <= len(poles) <= 3 and all(d >= FLOOR for _, d in poles)
    assert all(0 < r and (i == 0 or poles[i-1][0] < r) for i, (r, d) in enumerate(poles))
    assert (m0, m1, m2, m3) == (Q(175, 27), Q(55, 36), Q(7, 12), Q(9, 20))
    assert observables(poles) == (Q(1), Q(35, 12), Q(7, 12), Q(11, 12))
    assert quadrature(poles[0][0], poles[-1][0]) == poles
    # The only possible monic two-node polynomial is t² - 7t/5 + 6/25.
    assert det > 0 and m2-Q(7, 5)*m1+Q(6, 25)*m0 == m3-Q(7, 5)*m2+Q(6, 25)*m1 == 0
    assert 1400**2 < 4*9375*1455 and 30040**2 < 4*86025*13827
    a, b = root_interval(polynomial, Q("0.04404888292063"), Q("0.04404888292065"))
    c, e = root_interval(cap_polynomial, Q("0.05937265031602"), Q("0.05937265031603"))
    uncapped_dy = check_other_weights(a, b, None)
    capped_dy = check_other_weights(c, e, Q(2))
    # Degrees at most 3 and 5, respectively. Exact evaluations verify the polynomial identities.
    for i in range(1, 7):
        x = Q(i, 40)
        L = det/(m2-2*x*m1+x*x*m0)
        assert L*x*(x*x+S*S)-FLOOR == polynomial(x)/(20*(700*x*x-330*x+63))
        A, B, C = 2*m0-m1, 2*m1-m2, 2*m2-m3
        K = (A*C-B*B)/((2-x)*(A*x*x-2*B*x+C))
        assert K*x*(x*x+S*S)-FLOOR == cap_polynomial(x)/(20*(2-x)*(6175*x*x-2670*x+387))
    slow = poles[0][0]
    assert b < slow and 100*(slow/a-1) < Q("0.024")
    cap_example = quadrature(Q(3, 50), Q(2))
    assert min(w for _, w in cap_example) >= FLOOR
    for x, z in [(Q("0.04405"), Q(10**5)), (Q("0.04404889"), Q(10**8)),
                 (Q("0.044048882921"), Q(10**12))]:
        family = quadrature(x, z)
        assert x < family[1][0] < z and min(w for _, w in family) > FLOOR
    return {"reference_slowest_rate": "1/5", "witness_rate": str(slow),
            "time_ratio": str(Q(1, 5)/slow), "observables": list(map(str, observables(poles))),
            "moments": list(map(str, (m0, m1, m2, m3))),
            "uncapped_infimum_enclosure": ["0.04404888292063", "0.04404888292065"],
            "cap_2_minimum_enclosure": ["0.05937265031602", "0.05937265031603"],
            "witness_excess_above_infimum_percent_less_than": 0.024,
            "limiting_middle_weight_interval_rounded": uncapped_dy,
            "cap_2_middle_weight_interval_rounded": capped_dy,
            "rational_cap_2_control": [[str(x), str(d)] for x, d in cap_example]}


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
