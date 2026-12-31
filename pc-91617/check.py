"""Exact certificate for the scalar inequality. Python 3.8+, standard library."""
from fractions import Fraction as Q
from itertools import product
from math import comb
import hashlib

# Lower bounds for the entropy tail weights, in thousandths.
T = [1000, 278, 158, 110, 84, 68, 57]
D = (7, 7, 14)


def check_tails():
    # ln 2 = 2 atanh(1/3). Even the first four terms suffice here.
    lo = 2 * sum(Q(1, (2*j+1)*3**(2*j+1)) for j in range(4))
    tail = Q(1)
    for i in range(1, 7):
        tail -= 1 / (2*lo*i*(2*i-1))
        assert 1000*tail > T[i]
    return lo


def power_coefficients():
    # Coefficients of 1000*2^14 P(U,V,t) in monomial order.
    p = {k: 0 for k in product(*(range(d+1) for d in D))}
    for j in range(7):
        # + (1-t^2) * sum_{j>=1} T_j t^{2j}
        if j:
            p[0, 0, 2*j] += T[j] * 2**14
            p[0, 0, 2*j+2] -= T[j] * 2**14
        # T_j * s^2 (1-s^2)^j at both a+b and a-b
        for k in range(1, j+2):
            c = T[j]*(-1)**(k-1)*comb(j, k-1)
            for i in range(k+1):
                l = k-i
                # Even powers of both a and b survive. U=u^2, V=v^2.
                b = 2*c*comb(2*k, 2*i)*2**(14-2*k)
                for h in range(2*i+1):
                    for m in range(2*l+1):
                        p[i, l, h+m] += b*comb(2*i, h)*comb(2*l, m)*(-1)**m
    for i, l, sign in [(1, 0, 1), (0, 1, -1)]:
        p[i, l, 0] -= 1000 * 2**13
        p[i, l, 1] -= sign * 1000 * 2**13
    return p


def certificate():
    p = power_coefficients()
    for r, d in enumerate(D):
        b = {}
        for index in p:
            k = index[r]
            b[index] = sum(Q(comb(k, i), comb(d, i)) *
                           p[index[:r] + (i,) + index[r+1:]] for i in range(k+1))
        p = b
    return {i: Q(v, 1000*2**14) for i, v in p.items()}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print("lower bound on ln(2)", check_tails())
    b = certificate()
    assert len(b) == 960 and min(b.values()) >= 0
    print("coefficients", len(b), "zero", sum(x == 0 for x in b.values()),
          "least positive", min(x for x in b.values() if x))
    print("zero indices", [k for k,v in b.items() if not v])
    text = "".join("%s\n" % b[k] for k in sorted(b))
    print("SHA-256 of lexicographically ordered rational values",
          hashlib.sha256(text.encode()).hexdigest())

