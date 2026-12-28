"""Compare the two cluster kernel formulas on every response interval, exactly."""
from fractions import Fraction as F
from itertools import product

def audit(s, d, r):
    # Outside to inside. Squared radii ratios expressed by r, depth increases.
    I = range(len(d))
    R = [F(1)]
    for a in r:
        R.append(R[-1]*a)
    p = [a**5 for a in R]
    rho = [s+sum(d[:i+1]) for i in I]
    b = [rho[i]+sum(d[j]*(R[j]/R[i])**6 for j in I if j>i) for i in I]
    K = [[d[i]*((b[i]-F(2,5))*int(i==j)-F(3,5)*d[j]*
                 min(p[i],p[j])/max(p[i],p[j])) for j in I] for i in I]
    total = F(0)
    for u in I:
        background = s+sum(d[:u])
        for v in I:
            if u>v:
                continue
            direct = sum(K[i][j]*p[i]*p[j] for i in I for j in I if i>=u and j>=v)
            factored = F(0)
            for i in I:
                if i<v:
                    continue
                bracket = b[i]-F(2,5)-F(3,5)*(rho[i]-background+
                    sum(d[j]*(p[j]/p[i])**2 for j in I if j>i))
                assert 0 < bracket <= F(2,5)*(s+sum(d)-1)+F(3,5)*background
                factored += d[i]*p[i]**2*bracket
            assert direct == factored and direct > 0
            if u==v:
                total += F(6,5)*direct*(p[u]**(-2)-(p[u-1]**(-2) if u else 0))/background
    assert total <= F(6,5)*sum(d)*(1+F(2,5)*(sum(d)-1)/s)
    if len(d)==1:
        assert total == F(6,5)*sum(d)*(1+F(2,5)*(sum(d)-1)/s)

count = 0
for n in range(1,5):
    for d in product([F(1,19),F(2,3),F(2)], repeat=n):
        for r in product([F(3,17), F(1000,1001)], repeat=n-1):
            for s in [F(1), F(5,3), F(103)]:
                audit(s,d,r)
                count += 1
print("Exact group kernel and trace comparisons:",count)
assert F(3,2)*(1+F(1,5)) < 2
assert F(3,4)-F(2,3) > F(2,5)*F(3,4)*F(1,4)
print("Double resonance price and two-step comparison: passed")
