"""Exact sign and normalization checks with free Wick contractions."""
import json
from fractions import Fraction as F

# In the radial frame with first axis n, F has three electric and
# three magnetic entries. The two-form propagator is diag(-I3,I3)
# in units 1/(pi^2 |x|^4). T_nn has coefficients -1/2,+1/2.
# Four single-contraction choices, then project each remaining square to S/12.
vals = [-1]*3 + [1]*3
tree = sum(4*F(i,2)*2*i*F(1,12) for i in vals)
assert tree == 2
omega = 2  # units of pi^2
assert tree * omega == 4

# Second check including all components. Take four signs from distances
# with x,y on the first axis, z arbitrary on that axis.
from itertools import combinations
pairs = list(combinations(range(4),2))
comp = []
for j in range(4):
    a = [F(1,2)-int(j in pair) for pair in pairs]
    comp.append(sum(4*t*2*s*F(1,12) for t,s in zip(a,vals)))
assert comp == [tree] + [-tree/3]*3
assert sum(comp) == 0
# Sphere at each puncture has total dilation weight minus half
# the logarithmic derivative. Reverse either sign as a negative control.
log_derivative = [-8,0,4]
a = [-F(x,2) for x in log_derivative]
assert [x/omega for x in a] == [2,0,-1]
assert a[0]*2 - log_derivative[0] != 0
# Evaluate a family of transverse corrections with no radial part.
# Trace fixes the remaining transverse ambiguity, in the O(3) fixed sector.
for k in range(-6,7):
    radial, tangent = -F(1), F(k,3)
    assert (radial + 3*tangent == 0) == (k == 1)
print(json.dumps(dict(tree_pi2=list(map(str,comp)), flux_through_two=list(map(str,a)), wrong_sign_rejected=True)))
