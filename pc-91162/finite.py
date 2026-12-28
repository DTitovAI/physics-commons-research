"""PC-91162, Section 10. Rational enclosures for an admissible example and the endpoint.
Run with Python 3.9 or later, assertions enabled. No input files or packages.
"""
from fractions import Fraction as Q
from math import isqrt

D = 10**20

def down(x):
    return Q(x * D // 1, D)

def up(x):
    return -down(-x)

def root(x):
    i = isqrt(x * D**2 // 1)
    a, b = Q(i, D), Q(i+1, D)
    assert a*a <= x < b*b
    return a, b

def log1(x):
    # log x, 1 <= x <= 2. Tail bounded by a geometric series.
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    n = 24
    a = 2*sum(z**(2*k+1)/(2*k+1) for k in range(n))
    return down(a), up(a+2*z**(2*n+1)/((2*n+1)*(1-z*z)))

def brackets(x):
    return down(x), up(x)

# At time t_i, X_i = exp(t_i), Y_i = exp(S(t_i)), Z_i = exp(S(t_i)-t_i).
# r is the common multiplicative shift. The last interval is shorter.
r = Q(10031,10000)
X = [r**i for i in range(224)]+[Q(2)]
assert X[-2] < 2 < X[-2]*r
Y, Z = [], []
for x in X:
    a, b = root(9*x*x+1)
    Y.append((down(3*x+a), up(3*x+b)))
    Z.append((down(3+a/x), up(3+b/x)))

def charge(start, top, bottom):
    # All arguments are intervals in exponential coordinates before shifting s.
    # Integral on one descending facet = 4*r*(top-bottom)/(start^2 * top^2).
    a,b = start
    c,d = top
    e,f = bottom
    assert f < c and e > r and a >= 1
    assert d < r*(3*a + root(9*a*a+1)[0])
    return down(4*r*(c-f)/(b*b*d*d)), up(4*r*(d-e)/(a*a*c*c))

fees = []
for i in range(0,224,7):
    j = i+7
    fees.append(charge(brackets(X[i]), Z[i], Z[j]))
    for l in range(i,j):
        start = down(X[j]*Y[l][0]/Y[j][1]), up(X[j]*Y[l][1]/Y[j][0])
        fees.append(charge(start, Y[l+1], Y[l]))
assert len(fees) == 256
lo, hi = map(sum, zip(*fees))
a,b = root(Q(37))
c,d = root(Q(40))
old_lo,old_hi = 7/(3*(b+6)), 7/(3*(a+6))
assert hi < Q(1931,10000) < old_lo

# Endpoint H = sqrt(37)-6 + 4*[sqrt(36+x^2)-6 log(sqrt(36+x^2)+6)]_1^2 - 2 J_g.
# 2 J_g = 2 sqrt(40)-sqrt(37) + 36 log((2+sqrt(40))/(1+sqrt(37))) - 12.
lglo, lghi = log1((2+c)/(1+b))[0], log1((2+d)/(1+a))[1]
lower2,upper2 = 2*c-b+36*lglo-12, 2*d-a+36*lghi-12
ratio_lo,ratio_hi = log1((6+c)/(6+b))[0], log1((6+d)/(6+a))[1]
h_lo = a-6+4*(c-b-6*ratio_hi)-upper2
h_hi = b-6+4*(d-a-6*ratio_lo)-lower2
assert 0 < upper2/2 < h_lo < h_hi < lo
assert Q(19241308969,10**11) < h_lo and h_hi < Q(19241308971,10**11)
for name,u,v in [('point limit',h_lo,h_hi), ('256 facets',lo,hi), ('withdrawn',old_lo,old_hi)]:
    # Outward rounding to 13 places. All comparisons above use rationals.
    print(name, '[0.%013d, 0.%013d]' % (u*10**13//1,-(-v*10**13//1)))
print('Strict comparison verified with rational bounds.')
