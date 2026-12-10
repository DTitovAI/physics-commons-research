"""Exact five-mode Bell-pair witness and determinant identities. Requires SymPy."""

from itertools import combinations
from math import factorial
import json
import sympy as s


def make_circuit():
    e = s.eye(4)
    basis = e.hstack(e[:, 0]+e[:, 2], e[:, 1]+e[:, 3],
                     e[:, 0]-e[:, 2], e[:, 1]-e[:, 3])/s.sqrt(2)
    h2 = s.Matrix([[1, 1], [1, -1]])
    h4 = s.kronecker_product(h2, h2)/2
    rotate = basis * s.diag(1, s.I, 1, 1) * h4.T
    v = s.ones(4, 1)/s.sqrt(6)
    c = 1/s.sqrt(3)
    signal = e + (c-1)*s.ones(4)/4
    top = (rotate*signal).row_join(-rotate*v)
    return top.col_join(v.T.row_join(s.Matrix([[c]]))).applyfunc(s.simplify)


def fock_check(u):
    assert (u.H*u-s.eye(5)).applyfunc(s.simplify) == s.zeros(5)
    # Multiplying creation polynomials counts every route through the five outputs.
    field = s.QQ.algebraic_field(s.sqrt(2), s.sqrt(3), s.I)
    entries = [[field.from_sympy(u[i, j]) for j in range(4)] for i in range(5)]
    state = {(0,)*5: field.one}
    for j in range(4):
        nxt = {}
        for key, coefficient in state.items():
            for i in range(5):
                out = list(key)
                out[i] += 1
                out = tuple(out)
                nxt[out] = nxt.get(out, field.zero) + coefficient*entries[i][j]
        state = nxt
    assert len(state) == 70
    probabilities = {}
    for key, coefficient in state.items():
        amp = field.to_sympy(coefficient)
        p = s.simplify(amp*s.conjugate(amp))
        for count in key:
            p *= factorial(count)
        probabilities[key] = p
    assert sum(probabilities.values()) == 1
    clicks = {key: p for key, p in probabilities.items() if key[-1] == 2}
    first, second = (1, 0, 1, 0, 2), (0, 1, 0, 1, 2)
    assert len(clicks) == 10
    assert state[first] == state[second]
    assert {k: p for k, p in clicks.items() if p} == {first: s.Rational(1,18), second: s.Rational(1,18)}
    return {"all_patterns": len(state), "two_in_detector_patterns": len(clicks),
            "two_Bell_components_each": "1/18", "relative_amplitude": "1",
            "total_Fock_probability": "1", "bunched_success": str(sum(clicks.values()))}


def identities():
    v = s.Matrix(s.symbols("v0:4", real=True))
    t = s.prod(v)
    m = s.zeros(4)
    for i, j in combinations(range(4), 2):
        m[i,j] = m[j,i] = s.prod(v[k] for k in range(4) if k not in (i,j))
    assert s.expand((m*(s.eye(4)-v*v.T)).trace()+12*t) == 0
    assert s.factor(m.det()+3*t**2) == 0
    u = s.symbols("u")
    assert s.expand((2*u**2-1)-(3-2*u)*u**4
                    -(u-1)*(u**2*(2*u+1)*(u-1)+u+1)) == 0
    values = []
    for k in range(1,5):
        x = s.Rational(4,4+k)
        values.append(k**2*x**4*(1-x)**k)
    assert values.index(max(values)) == 1 and max(values) == s.Rational(64,729)
    return {"det_M": "-3*(product v)^2", "trace_B": "-12*(product v)",
            "pooled_relaxation_squared_candidates": list(map(str,values)),
            "pooled_upper": "2*sqrt(3)/27"}


if __name__ == "__main__":
    print(json.dumps({"witness": fock_check(make_circuit()), "symbolic": identities()},indent=2))
