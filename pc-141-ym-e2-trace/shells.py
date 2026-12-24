"""Sample the filter, finite products and the two-sign-change example."""
import math
import json
from fractions import Fraction as Q

def sinc(u):
    return math.sin(u)/u if u else 1.

def partial(s, n):
    z = math.sqrt(s)
    return math.prod((1-s/(4**j))*(math.sinh(z/2**j)/(z/2**j))**8
                     for j in range(1, n+1))

mx = max((1+(j/5000)**2)*abs(sinc(j/5000))**8 for j in range(1,100001))
assert 0 < mx < 1
for j in range(1,5):
    for n in range(j,10):
        assert partial(4**j,n) == 0
for s in (0.1,1.,6.,12.):
    assert abs(partial(s,30)) > 1.e-4
    assert abs(partial(s,30)-partial(s,20)) < 1.e-9

def sign(v,m):
    return 6*v*v-2-m*m*(1-v)**4

for m in (Q(1,10), Q(1), Q(9)):
    values = [sign(Q(j,500),m) for j in range(501)]
    assert all(a < b for a,b in zip(values,values[1:]))
    assert values[0] < 0 < values[-1]
    assert sum(a < 0 <= b for a,b in zip(values,values[1:])) == 1
    assert m*m - m*m == 0 and (2*m)**2-m*m > 0

print(json.dumps(dict(filter_grid=100000, max_away_from_zero=round(mx,10),
                      exact_finite_zero_checks=30, off_shell_values=4,
                      sign_change_masses=3, rate_ratio=2),sort_keys=True))
