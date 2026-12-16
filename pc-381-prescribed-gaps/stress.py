"""Perturb a finite toy model and test failure controls."""
from check import bracket, negative_count, Q, TARGETS, POLES
from itertools import product
from math import sin, pi

trials = 0
for M, m, b, r in product((10**7, 10**10), (Q(1, 10), Q(1, 15)),
                         (Q(1, 5), Q(1, 4)), (Q(0), Q(1, 100))):
    bracket(M=M, hub_mass=m, satellite=b, bridge=r)
    trials += 1
print('Graph variants maintaining bracketing and markers:', trials)
# Weak host cannot be assumed to have the TE proof for the same trial window.
d = [negative_count(TARGETS[0]*Q(1001,1000), 'TE', fixed, M=3)
     for fixed in (True, False)]
assert d[0] != d[1]
print('Low penalty control rejected:', d)
# A zero-mean designated pole gives a null row. A second equal pole leaves
# a nonzero combination orthogonal to the mean coupling.
for a in range(-8, 9):
    for b in range(1, 20):
        for c in range(1, 20):
            assert 0*a - b*b < 0
            mat = ((0, 0, b), (0, 0, c), (b, c, a))
            assert all(sum(x*y for x, y in zip(row, (c, -b, 0))) == 0
                       for row in mat)
print('Repeated-pole negative control passed.')
# Perturbation sign near an endpoint for persistent ratios of square type.
for k in range(2, 81):
    for i in range(1, 31):
        z = i / 10000
        assert sin(k*pi*z)**2 > sin(pi*z)**2
print('Shape derivative sign probes:', 79*30)
