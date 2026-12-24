"""Rational finite spectra and minors, with floating log comparisons."""
from math import log, sqrt
from fractions import Fraction as F
from itertools import product
import json


def assess(levels, n):
    def trace(s):
        return 1+sum(d*r**s for d, r in levels)
    m = -log(float(max(r for d, r in levels)))
    B = log(float(trace(1)))
    P = trace(2*n)/trace(n)**2
    E = 1-P
    # Use the rational complement, avoiding loss of a tiny deficit.
    G = 2*log(1+sqrt(float(2*P-1)))-log(float(2*E)) if P > F(1, 2) else 0
    assert G/n <= m+1e-11
    assert m <= (G+B+log(1+sqrt(2)))/(n-1)+1e-11
    assert n*m-G <= B+m+log(1+sqrt(2))+1e-11
    assert abs(-log(float(E))-n*m) <= B+m+log(2)+1e-11
    if len(levels) == 1 and levels[0][0] == 1:
        assert abs(G/n-m) < 1e-11
    return int(P > F(1, 2))


counts = [0, 0]
for n, r, d, j in product([2, 4, 8, 15, 32], [F(1, 3), F(2, 3), F(9, 10), F(999, 1000)],
                           [1, 2, 7, 10**4], [0, 1, 31]):
    a = [(d, r)]+([(j, r**2)] if j else [])
    counts[assess(a, n)] += 1

# A sequence with constant gap and growing multiplicity, with a=1.
for V in [16, 64, 256, 1024]:
    K = 2**V
    n = int(sqrt(V))
    assert not assess([(K, F(1, 2))], n)
    assert assess([(K, F(1, 2))], 2*V)
    M, j = 2, 1
    R = lambda t: 1+F(K, 2**(M*t))
    value = R(j+1)**(j+2)/R(j+2)**(j+1)
    assert abs(value/K-1) < F(1, 100)
# Equality threshold and a strictly positive symmetric kernel example.
assert (1+4*F(1, 16)**2)/(1+4*F(1, 16))**2 > F(1, 2)
assert F(1+2*F(1, 4))/(1+2*F(1, 2))**2 < F(1, 2)
assert (1+2*F(1, 4)**2)/(1+2*F(1, 4))**2 == F(1, 2)
assert not assess([(2, F(1, 2))], 2)
K = [[5, 2, 1], [2, 4, 2], [1, 2, 5]]
inds = range(len(K))
S = [[sum(K[i][k]*K[k][j] for k in inds) for j in inds] for i in inds]
Z = sum(S[i][i] for i in inds)
Z2 = sum(c*c for row in S for c in row)
minors = sum((K[x][y]*K[u][v]-K[u][y]*K[x][v])**2
             for x, y, u, v in product(inds, repeat=4))
assert minors == 2*(Z**2-Z2) > 0
print(json.dumps(dict(low_high=counts, deficit=str(F(minors, 2*Z**2)),
                      multiplicity_cases=4, threshold_case=True)))
