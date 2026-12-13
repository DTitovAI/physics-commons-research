"""Exact examples of the simultaneous inequalities. No numerical PDE inference."""
from fractions import Fraction as Q
assert __debug__
def small(k): return Q(1, 2**k)
m, rho, B = small(12), small(24), small(12)
C, Cv, L = 100, 20, 30
assert 100*(1+Cv+L)**2*rho < 1
old_t = old_n = None
for j in range(1, 49):
    n = 2**(90+81*j)
    a, b = m/n, B*rho**j
    r = small(34+27*j)
    assert r**3 == a
    assert n*a == m and 8*(1+Cv)*C*n*a*r < b/16
    d = small(j+6)/n
    t = d**2*b**2/(n+1)**2
    w = t*a*a
    assert 8*d == small(j+3)/n
    assert 2*w+4*C*t < d
    assert 2*C*t < d
    # exp(-d/(2e)) <= 6*(2e/d)^3, (1+1/e) <= 2/e at e <= t.
    assert 2*C*(n+1)*6*8*t**2/d**3 < b/16
    assert C*m*a*a*Q(16,15) < b/8
    assert 3*(1+Cv)*C*n*a*r + Cv**2*b*rho + b/16 < b
    if old_t:
        assert t < old_t/16 and n > (2/rho)**3*old_n
    old_t, old_n = t, n
print("48 rational groups, including one restart, short heat and localization budgets: OK")
print("Variation per full group:", 2*m)
# A rational contact construction using width 2^(-2j^2), slopes j.
length = variation = Q()
for j in range(2, 65):
    width = small(2*j*j)
    count = (2**(2*j*j))//(10*j*j)
    length += width*count
    variation += j*width*count
    assert j*width*count >= Q(1,20*j)
assert length < 1
print("63 contact blocks: length < 1, variation per block at least 1/(20j)")
# Linear-start split and localization under reduction of each amplitude cap.
for i in range(1,37):
    r = small(i)
    a = r**3
    for k in range(120):
        s = small(k)
        assert min(a,r*s)**2 <= a*s
print("4320 short-time comparisons: OK")
