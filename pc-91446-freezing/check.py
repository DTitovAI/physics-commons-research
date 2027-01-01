"""Exact certificate for the uniform moving-edge margin. Python 3, no dependencies."""
from fractions import Fraction as F


def lower_l(a):
    # Degree 25 Taylor polynomial of exp(-y), below it for every y>0.
    y = F(247, 50) / a
    term = total = F(1)
    for n in range(1, 26):
        term *= -y / n
        total += term
    return max(F(0), F(81, 100) * total)


def lower_x(b):
    term = total = F(1)
    for n in range(1, 10):
        term *= b / (2*n+1)
        total += term
    return 1 / (total + term * b / 21 / (1-b/23))


def partition(a, b, depth=0):
    low, high, x = lower_l(a), b/(b+2), lower_x(b)
    assert 0 <= low <= high <= 1 and 0 < x <= 1
    lower = min(a*v*(1-v)+x*(2-v)-1+low*(1-x) for v in (low, high))
    if lower > F(2, 25):
        yield a, b, depth, lower
        return
    assert depth < 20
    mid = (a+b) / 2
    yield from partition(a, mid, depth+1)
    yield from partition(mid, b, depth+1)


if __name__ == "__main__":
    assert lower_x(F(1)) > F(2, 3)
    assert lower_l(F(6)) > F(1, 3)
    leaves = list(partition(F(1), F(6)))
    assert leaves[0][0] == 1 and leaves[-1][1] == 6
    assert all(x[1] == y[0] for x, y in zip(leaves, leaves[1:]))
    margin = min(row[3] for row in leaves)
    assert margin > F(2, 25)
    print("Exact cells:", len(leaves), "maximum bisection depth:", max(t[2] for t in leaves))
    print("Minimum certified lower bound on twice the slack, rounded down in millionths:",
          (margin * 10**6) // 1)
    print("Global slack > 1/25. RMS coefficient:", 1/(2/F(49, 25)-1)+1)

# Separate fixed arithmetic enclosure of (9) on [1,6]. Positive series for exp and a different tail for x.
def upper_series(u,steps):
    term=s=F(1)
    for j in range(1,21):
        term*=u/steps(j)
        s+=term
    return s+term*u/(steps(21)-u)
m=F(1)
for j in range(5*1024):
    a,b=1+F(j,1024),1+F(j+1,1024)
    x0=1/upper_series(b,lambda n:2*n+1)
    l0=F(81,100)/upper_series(F(247,50)/a,lambda n:n)
    for v in [l0,b/(b+2)]:
        m=min(m,a*v*(1-v)+x0*(2-v-l0)-1+l0)
assert m>F(2,25)
print("Independent positive-series, 5120-cell certificate, min millionths:", int(m*10**6))
