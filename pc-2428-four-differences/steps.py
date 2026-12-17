"""Step count in Section 4. Test point from Physics Commons review #2069."""
from fractions import Fraction as F

# Cubing brackets the irrational shift without floating point.
lo, hi = F(208, 100), F(209, 100)
assert lo**3 < 9 < hi**3
y = F(19, 20)
assert 3 < y + lo < y + hi < 4
worst = {}
for i in range(100):
    for j in range(1, 301):
        y, rho = F(i, 100), F(j, 100)
        n = (y + rho) // 1
        trail = [y] + [y + rho - k for k in range(n+1)]
        assert 0 <= trail[-1] < 1
        assert 0 <= min(trail) <= max(trail) < 4
        assert n <= (2 if rho <= 2 else 3)
        band = (j+99)//100
        worst[band] = max(worst.get(band, 0), n+1)
assert worst == {1: 2, 2: 3, 3: 4}
print("30000 paths checked; maximal differences by unit band:", worst)
