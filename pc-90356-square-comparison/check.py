"""Exact checks for the square comparison. Python 3, standard library."""
from fractions import Fraction as Q
from math import factorial

def atan_inv(m):
    # Consecutive alternating sums enclose arctan(1/m).
    a = sum(Q((-1)**i, (2*i+1)*m**(2*i+1)) for i in range(16))
    return a, a+Q(1, 33*m**33)

a,b = atan_inv(5)
c,d = atan_inv(239)
lo, hi = Q(31415926535,10**10), Q(31415926536,10**10)
assert lo < 16*a-4*d < 16*b-4*c < hi

def cosh_bounds(x):
    s = sum(x**(2*j)/factorial(2*j) for j in range(37))
    rho = x*x/(76*75)
    assert 0 < rho < 1
    return s, s+x**74/factorial(74)/(1-rho)

def signed_sum(bounds):
    return tuple(sum((-1)**j*t[(j+i)%2] for j,t in enumerate(bounds)) for i in range(2))

u_terms, q_terms = [], []
for i in range(4):
    x,y = (2*i+1)*lo/2, (2*i+1)*hi/2
    l,h = cosh_bounds(x)[0], cosh_bounds(y)[1]
    u_terms.append((2/y**3/h,2/x**3/l))
    q_terms.append((x/h,y/l))
# Four terms give a lower bound, three an upper bound for the alternating sums.
slo,shi = signed_sum(u_terms)[0],signed_sum(u_terms[:3])[1]
glo,ghi = signed_sum(q_terms)[0],signed_sum(q_terms[:3])[1]
u0,u1 = Q(1,2)-shi,Q(1,2)-slo
assert Q(294685,10**6) < u0 <= u1 < Q(294686,10**6)
r,t = Q(1063,1000), Q(1064,1000)
assert r**2 < 1/(3*u1) < 1/(3*u0) < t**2
assert 0 < glo <= ghi and 3*u1*ghi < Q(485,1000)
print('Square center torsion at half-side 1 in (0.294685, 0.294686)')
print('1.063 < R < 1.064 and |q4| < 0.485')
# Sum |q_n|^2 R^(2n). On removing n=4 the multiplier is >=448/R^2.
C = Q(485,1000)**2*t**8
D = 144*t*t/Q(314,100)
Y = (1-Q(48,448))*C + t*t*D/448
assert D < 52 and Y < Q(48,100)
assert 72*t*t < 82
print('Square budget < 0.48 and cavity Dirichlet budget < 82')
def mult(n):
    return (n-1)*r**(2*n-2)+Q(300,n*n)*r**(2*n)
assert all(mult(n) > Q(53,2) for n in range(4,12))
assert 11*r**22 > Q(53,2)
assert min(range(4,12),key=mult)==6
assert (82+300*Q(48,100))/Q(53,2) == Q(452,53) < 9
print('Checked n=4,...,11 and the increasing first term from n=12')
print('Combined bound < 452/53 < 9')
