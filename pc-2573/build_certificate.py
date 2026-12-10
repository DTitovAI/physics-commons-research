"""Build an exact sum-of-squares certificate for the four-qubit feedback bound.

Run with Python 3 and SymPy. Only the generated certificate is given to the
official checker. All inequalities below are on the normalized state sphere.
"""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

from sympy import QQ
from sympy.polys.rings import ring


NAMES = [f"{part}{j}" for part in ("x", "y") for j in range(5)] + ["u", "v"]
POLYS, *variables = ring(",".join(NAMES), QQ)
x, y, u, v = variables[:5], variables[5:10], *variables[10:]
weights = (1, 4, 6, 4, 1)
population = [w * (a*a+b*b) for w, a, b in zip(weights, x, y)]
S = sum(population)
disk = 1-u*u-v*v
z = sum((j-2)*p for j, p in enumerate(population))


def rat(value):
    value = Q(value)
    return QQ(value.numerator, value.denominator)


class Squares:
    """Positive squares in the quadratic module of the closed control disk."""

    def __init__(self):
        self.entries = []

    def add(self, weight, polynomial, disk_power=0):
        weight = Q(weight)
        assert weight >= 0
        if not weight or not polynomial:
            return
        # Two disk factors form an ordinary square.
        self.entries.append((weight, polynomial * disk**(disk_power//2), disk_power % 2))

    def include(self, other, weight=1):
        for c, p, d in other.entries:
            self.add(c*weight, p, d)

    def product(self, left, right, weight=1):
        for a, p, d in left.entries:
            for b, q, e in right.entries:
                self.add(weight*a*b, p*q, d+e)

    def expand(self):
        return sum((rat(c)*p**2*(disk if d else 1) for c, p, d in self.entries),
                   POLYS.zero)

    def encode(self):
        # Merge repeated squares and absorb the coefficient of a pure monomial.
        groups = [defaultdict(Q), defaultdict(Q)]
        for weight, poly, degree in self.entries:
            if len(poly) == 1:
                powers, c = next(iter(poly.items()))
                weight *= Q(int(c.numerator), int(c.denominator))**2
                poly = POLYS.from_dict({powers: QQ.one})
            key = tuple(sorted(poly.items()))
            groups[degree][key] += weight
        return [[[str(weight), encode_poly(POLYS.from_dict(dict(key)))]
                 for key, weight in group.items()] for group in groups]


def populations(coeffs):
    out = Squares()
    for j, coefficient in enumerate(coeffs):
        for component in (x[j], y[j]):
            out.add(coefficient*weights[j], component)
    return out


def complex_product_parts(i, j):
    """Real and imaginary parts of conj(z_i) z_j."""
    return x[i]*x[j]+y[i]*y[j], x[i]*y[j]-y[i]*x[j]


class Edge:
    def __init__(self, i):
        self.i, self.j = i, i+1
        j = self.j
        self.h2 = (4-i)*(i+1)
        self.a = Q(4-i, 5)
        self.q = Q(self.h2, 25)
        self.p, self.high = population[i], population[j]
        real, imag = complex_product_parts(i, j)
        self.cross = weights[i]*(4-i)*(v*real+u*imag)
        self.T = rat(Q(self.h2, 5))*self.high+self.cross
        self.mismatch = self.p-rat(self.q)*self.high

    def edge_squares(self, swap=False, sign=1):
        """H = p+q p_high+2k; swapped form = q p+p_high+2k.

        Here k is one fifth of the Hamiltonian contribution to the current.
        """
        i, j = self.i, self.j
        out = Squares()
        if swap:
            alpha = self.a * Q(weights[i], weights[j])
            scalar = rat(sign * alpha)
            out.add(weights[j], x[j]+scalar*(v*x[i]-u*y[i]))
            out.add(weights[j], y[j]+scalar*(v*y[i]+u*x[i]))
            for component in (x[i], y[i]):
                out.add(weights[j]*alpha**2, component, 1)
        else:
            scalar = rat(sign*self.a)
            out.add(weights[i], x[i]+scalar*(v*x[j]+u*y[j]))
            out.add(weights[i], y[i]+scalar*(v*y[j]-u*x[j]))
            for component in (x[j], y[j]):
                out.add(weights[i]*self.a**2, component, 1)
        return out

    def determinant(self, scale):
        """scale * (|z_i z_j|^2-Re(conj(z_i)(v-iu)z_j)^2)."""
        i, j = self.i, self.j
        real, imag = complex_product_parts(i, j)
        out = Squares()
        out.add(scale, v*imag-u*real)
        for first in (x[i], y[i]):
            for second in (x[j], y[j]):
                out.add(scale, first*second, 1)
        return out

    def remaining(self, sign):
        """1+q minus p+q p_high plus signed interference."""
        out = self.edge_squares(swap=True, sign=sign)
        out.include(populations([0 if j in (self.i, self.j) else 1+self.q
                                 for j in range(5)]))
        return out

    def mismatch_bound(self):
        # (1+q)H - (p-q p_high)^2.
        out = self.determinant(4*(weights[self.i]*self.a)**2)
        out.product(self.edge_squares(), self.remaining(+1))
        return out

    def current_determinant(self):
        # h^2 H p_high - T^2. Use B=conj(v-iu)z_i+a z_j.
        i, j = self.i, self.j
        real, imag = complex_product_parts(i, j)
        scale = (weights[i]*(4-i))**2
        out = Squares()
        out.add(scale, u*real-v*imag)
        for first in (x[i], y[i]):
            for second in (x[j], y[j]):
                out.add(scale, first*second, 1)
        return out

    def current_bound(self, use_high=False):
        out = self.current_determinant()
        if use_high:
            # h^2(1+q)p_high - T^2
            out.product(populations([int(j == self.j) for j in range(5)]),
                        self.remaining(-1), self.h2)
        else:
            # h^2 H - T^2
            out.product(self.edge_squares(),
                        populations([int(j != self.j) for j in range(5)]), self.h2)
        return out


def encode_poly(polynomial):
    return [[str(c), [n for n, power in zip(NAMES, monomial) for _ in range(power)]]
            for monomial, c in sorted(polynomial.items())]


def build():
    first, middle, upper = (Edge(i) for i in range(3))
    q, t = middle.q, first.q
    F, X, Y = population[2], middle.mismatch, first.mismatch
    D = 1+q*(1+t)
    J, K, tangent = Q(82,25), Q(123,100), Q(3,20)
    zstar = -q*(1+2*t)/D
    cx, cy = 1+2*t+zstar*(1+t), 2+zstar
    V = population[1]+z*X
    drift_x = rat(1+q)*middle.T-first.T-rat(q)*upper.T
    e0, e1 = first.edge_squares(), middle.edge_squares()
    m0, m1 = first.mismatch_bound(), middle.mismatch_bound()

    # Certify 2 X b_X + 2 J s_plus, with s_plus = H0+(1+t)H1+p3+p4.
    drift = Squares()
    l0, l1, l2 = J/2, Q(9,16), 2*J/(6*(1+q))
    lambda_x = 1/l0+(1+q)**2/l1+q**2/l2
    for edge, coefficient, penalty in [(first, -1, l0), (middle, 1+q, l1),
                                       (upper, -q, l2)]:
        drift.add(penalty, edge.T+rat(coefficient/penalty)*X)
        drift.include(edge.current_bound(use_high=edge is upper), penalty)
    drift.include(m1, lambda_x)
    drift.include(e1, 2*J*(1+t)-6*l1-(1+q)*lambda_x)
    drift.include(populations([0,0,0,0,2*J]))

    # Certify V-qF+K s_plus+(2/5)(1+zstar)T1.
    diffusion = Squares()
    alpha = Q(21,29)
    beta = cy**2/(4*alpha)
    diffusion.add(alpha, X-rat(cy/(2*alpha))*Y)
    diffusion.include(m1, cx+alpha)
    diffusion.include(m0, beta)
    diffusion.include(e0, K-(1+t)*beta)
    diffusion.include(e1, K*(1+t)+1+zstar-(1+q)*(cx+alpha))
    x_plus_q = populations([q,1+q,0,q,q])
    for j in (3,4):
        c = j-2-zstar
        pj = populations([int(i == j) for i in range(5)])
        diffusion.product(pj, x_plus_q, c)
        diffusion.include(pj, K-c*q)

    # Diffusion of X in each heterodyne quadrature (before multiplying by sqrt(rate)).
    op = [0, 1, -q, 0, 0]
    het = []
    for k in range(2):
        totals, selected = POLYS.zero, POLYS.zero
        for j in range(4):
            part = complex_product_parts(j, j+1)[k]
            term = (1 if k==0 else -1) * weights[j]*(4-j)*part
            totals += term
            selected += rat(op[j])*term
        het.append(2*(selected-totals*X))

    c = 2*J+16*tangent*K
    norm = c*D+16*tangent*q
    bound = (c+8*tangent**2)/norm
    extra = 32*tangent*Q(1,5)*(1+zstar)
    k0, k1 = Q(2,5)*c, Q(2,5)*c*(1+t)+extra
    storage = -(X**2+rat(k0)*population[0]+rat(k1)*(population[0]+population[1]))/rat(norm)
    gen_x_squared = 2*X*drift_x+8*V**2+sum(h**2 for h in het)/10
    generator = -(gen_x_squared+rat(k0)*first.T+rat(k1)*middle.T)/rat(norm)

    out = Squares()
    out.include(drift, 1/norm)
    out.include(diffusion, 16*tangent/norm)
    out.add(8/norm, V-rat(tangent))
    for h in het:
        out.add(1/(10*norm), h)
    residual = rat(bound)-F-generator-out.expand()
    multiple, remainder = residual.div(1-S)
    assert not remainder, "SOS identity did not hold on the normalized sphere"
    sos, control_sos = out.encode()
    certificate = {"storage": encode_poly(storage), "sos": sos,
                   "control_sos": control_sos, "sphere_multiplier": encode_poly(multiple)}
    return bound, certificate


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="file that will hold the certificate JSON")
    args = parser.parse_args()
    objective, certificate = build()
    args.output.write_text(json.dumps(certificate, separators=(",", ":"))+"\n")
    print(f"Certified bound {objective} = {float(objective):.12f}")
    print(f"Squares {len(certificate['sos'])} ordinary, {len(certificate['control_sos'])} control")
