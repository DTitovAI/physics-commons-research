"""Exact moment examples for the scalar test. Python 3, standard library."""
import json
from fractions import Fraction as F
n = 0
for i in range(1, 100):
    r = F(i, 100)
    k = r/(1-r)
    # E has exponential density k exp(-k E) on (0,infinity).
    one = [r**j for j in range(9)]
    many = [k/(k+j) for j in range(9)]
    assert one[:2] == many[:2] == [1, r]
    assert one[2] < many[2]
    assert all(many[j]**2 <= many[j-1]*many[j+1] for j in range(1, 8))
    n += 1
# Possible sharpness of surviving mass. The other atom goes to z=0.
for j in range(1,100):
    p = F(j,100)
    upper = F(3,4)
    eta = p*upper**3
    assert eta/upper**3 == p
    for b in (2, 10, 100, 1000):
        y = p*upper**3 + (1-p)*F(1,b)**3
        assert eta < y <= eta + F(1,b**3)
print(json.dumps(dict(matched_pairs=n, escape_examples=396, third_moments_distinguish=True), sort_keys=True))
