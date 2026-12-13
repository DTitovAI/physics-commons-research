"""Exact checks of the backward-fan relative entropy, contacts and pulse areas."""
from fractions import Fraction as Q
assert __debug__
def f(x): return x**2/2+x**4/4
def eta(x): return x**2/2+x**4/2
def fp(x): return x+x**3
def ep(x): return x+2*x**3
def q(x): return x**3/3+3*x**5/5+2*x**7/7
grid = [Q(j,12) for j in range(-12,13)]
for u in grid:
    for k in grid:
        E = eta(u)-eta(k)-ep(k)*(u-k)
        F = f(u)-f(k)-fp(k)*(u-k)
        P = q(u)-q(k)-ep(k)*(f(u)-f(k))
        assert E >= (u-k)**2/2 and F >= (u-k)**2/2
        assert E*(f(u)-f(k))-(u-k)*P <= -(u-k)**4/12
        # Interior fan. Test the full sign after adding the k_x term.
        tau = Q(7,5)
        kx = -1/((1+3*k*k)*tau)
        kt = -fp(k)*kx
        h = Q(1,7)
        d = 64*h/tau
        for psi in (Q(0),h/3,h):
            lhs = E*(f(u)-f(k)-d)+P*(k-u)
            lhs -= (1+6*k*k)*psi*(kt*(u-k)+kx*(f(u)-f(k)))
            assert lhs <= -d*E/2
print("625 nonquadratic covariance and 1875 signed fan checks: OK")
for r in grid[3:]:
    rho = 1+r
    for z in grid:
        for b in (Q(-3),Q(2),Q(5)):
            # Pair compatibility in (r,m) along both coordinate directions.
            for dr,dm in ((1,0),(0,1)):
                dz = (dm-z*dr)/rho
                dg = fp(r)*dr*z+(f(r)+b)*dz
                dq = ep(r)*fp(r)*dr+fp(r)*dr*z*z/2+(f(r)+b)*z*dz
                assert (ep(r)-z*z/2)*fp(r)*dr+z*dg == dq
print("3300 contact entropy directional checks: OK")
for j in range(1,41):
    a = Q(1,j+1)
    c = a/2
    assert a*c == a*a/2 and a**3/3-c*a*a/2 == a**3/12
    for n in range(1,25):
        t = Q(n,24)
        left = (c*t)**2/(2*t)
        right = a*(a*t-c*t)-((a*t)**2-(c*t)**2)/(2*t)
        assert left+right == a*a*t/4
        for w in (a/3, a, 5*a/4):
            assert min(a*w,a*a)**3 <= a**3*w*a**2
print("960 pulse area and 2880 width checks: OK")
