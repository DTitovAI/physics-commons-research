"""Exact checks for the wheel/whirl theorem. Requires SymPy for the algebra only."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
import json


def symbolic_identities():
    import sympy as sp
    q, C, a, b = sp.symbols("q C a b")
    d = 1-q
    L = sp.Matrix(2, 2, sp.symbols("l0:4"))
    R = sp.Matrix(2, 2, sp.symbols("r0:4"))
    tr = sp.trace
    m, n = L.det(), R.det()

    def difference(X, Y):
        return tr(X*L*R)*tr(Y*R*L) - (tr(L*R)-C)*tr(X*L*Y*R)

    def check(expr):
        for cell in expr if isinstance(expr, sp.MatrixBase) else [expr]:
            assert sp.cancel(cell) == 0, cell

    e, u, v = sp.Matrix([1, 0]), sp.Matrix([1, d]), sp.Matrix([[q, 1]])
    X, Y = e*v, u*e.T
    ell, r = (v*L*u)[0], R[0, 0]
    J = (sp.Matrix([[d, -1]])*R*sp.Matrix([1, -q]))[0]
    check(difference(X, Y) - (C*ell*r - m*r*J - n*ell*L[1, 1] + q*m*n))
    E = sp.diag(1, 0)
    check(difference(E, E) - (C*L[0, 0]*R[0, 0]-m*n
          -m*R[0, 1]*R[1, 0]-n*L[0, 1]*L[1, 0]))
    X0 = X.subs(q, 0)
    check(difference(X0, X0) - (n*L[1, 0]**2 + m*R[1, 0]**2
          + C*L[1, 0]*R[1, 0]))
    H, T = sp.Matrix([[q, 1], [1, -1/d]]), sp.diag(1, d*q)
    U, D = sp.eye(2) + a*X, sp.eye(2) + b*Y
    check(H*U*H.inv()-sp.Matrix([[1+q*a, 0], [a, 1]]))
    check(H*D*H.inv()-sp.Matrix([[1+b, d*b], [0, 1]]))
    check(T*U.T*T.inv()-D.subs(b, q*a))
    check(T*D.T*T.inv()-U.subs(a, b/q))
    return 7


def nullities(n):
    """Graphic cycle rank by union-find for every mask, independently of transfer."""
    edges = [(n, i) for i in range(n)] + [(i, (i+1) % n) for i in range(n)]
    out = []
    for mask in range(1 << (2*n)):
        parents = list(range(n+1))

        def root(i):
            while parents[i] != i:
                i = parents[i]
            return i

        nullity = 0
        for j, (x, y) in enumerate(edges):
            if mask >> j & 1:
                x, y = root(x), root(y)
                if x == y:
                    nullity += 1
                else:
                    parents[x] = y
        out.append(nullity)
    return out


def population(v, q, rho, nu):
    """Scaled exact inclusion sums for occupied edges, all singletons and pairs."""
    m, n = len(v), len(v)//2
    bare_rim = ((1 << n)-1) << n
    weights = [1]
    for activity in v:
        weights = ([w*activity.denominator for w in weights]
                   + [w*activity.numerator for w in weights])
    field = [rho.denominator*q.numerator**j*q.denominator**(n-j)
             for j in range(n+1)]
    sums = [w*field[j] for w, j in zip(weights, nu)]
    sums[bare_rim] = weights[bare_rim]*rho.numerator*q.denominator**n
    scale = prod(w.denominator for w in v)*rho.denominator*q.denominator**n
    for k in range(m):
        step = 1 << k
        for start in range(0, len(sums), 2*step):
            for j in range(start, start+step):
                sums[j] += sums[j+step]
    return sums, scale


def transfer(v, q, rho, missing):
    """Compute P or a derivative in physical parameters using a separate path."""
    n = len(v)//2
    A, B, C, D = 1, 0, 0, 1
    for j in range(n):
        a, b = v[j], 1/v[n+j]
        if j in missing:
            A, B, C, D = q*A, A, q*C, C
        else:
            A, B, C, D = (1+q*a)*A, a*A+B, (1+q*a)*C, a*C+D
        if n+j in missing:
            A, B, C, D = A+(1-q)*B, 0, C+(1-q)*D, 0
        else:
            A, C = (1+b)*A+(1-q)*b*B, (1+b)*C+(1-q)*b*D
    return A+D-(2-rho if not missing else 0)


def check_case(n, nu, v, q, rho, use_pairs=None, positive_pair=False):
    sums, scale = population(v, q, rho, nu)
    z = sums[0]
    P = transfer(v, q, rho, ())
    assert P*prod(v[n:])*scale == z
    fields = v[:n] + [1/x for x in v[n:]]
    pairs = use_pairs if use_pairs is not None else combinations(range(2*n), 2)
    singles = [transfer(v, q, rho, (i,)) for i in range(2*n)]
    count = 0
    for i, j in pairs:
        diff = singles[i]*singles[j] - P*transfer(v, q, rho, (i, j))
        observed = z*sums[(1 << i) | (1 << j)]-sums[1 << i]*sums[1 << j]
        # Derivatives use a cut on the rim, while exhaustive sums use occupation.
        sign = 1 if (i < n) != (j < n) else -1
        assert observed*P**2 == sign*fields[i]*fields[j]*diff*z**2
        if positive_pair:
            assert observed > 0
        elif q == 1:
            assert observed == 0
        else:
            assert observed < 0
        count += 1
    return count


def run():
    identities = symbolic_identities()
    cases = pairs = violations = 0
    for n in range(3, 9):
        nu = nullities(n)
        weights = [[Q(1)]*(2*n),
                   [Q(1+(j*j+7*j+3*n) % 23, 1+(7*j+n) % 19)
                    for j in range(2*n)]]
        for q in map(Q, ["0", "1/100", "1/3", "9/10", "999/1000", "1"]):
            for rho in sorted({q, (1+q)/2, Q(1)}):
                for v in weights:
                    pairs += check_case(n, nu, v, q, rho)
                    cases += 1
        # Finite positive fields for both necessity directions, for each wheel.
        for q, rho, ij in [(Q(1, 2), Q(1, 4), (0, n)),
                           (Q(0), Q(3, 2), (n, n+1)),
                           (Q(1, 2), Q(3, 2), (n, n+1))]:
            v = [Q(1, 1000)]*n + [Q(1000)]*n
            v[ij[0]] = v[ij[1]] = Q(1)
            violations += check_case(n, nu, v, q, rho, [ij], True)
    return {"symbolic_identities": identities, "wheel_sizes": list(range(3, 9)),
            "field_and_parameter_cases": cases, "pair_checks_inside": pairs,
            "strict_positive_controls_outside": violations, "all_checks_passed": True}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
