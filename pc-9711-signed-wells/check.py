"""Finite checks for the mass filter and the two-mode calculation. Python 3.9+."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import sin, pi, sqrt, log
from itertools import product

getcontext().prec = 70


def matrix(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def mul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x,y in zip(r,c)) for c in cols] for r in a]


def lin(a, b, x=1, y=1):
    return [[x*u+y*v for u,v in zip(r,t)] for r,t in zip(a,b)]


def filter_trace(a, B, s):
    n = len(a)
    I = matrix(n, lambda i,j: D(int(i == j)))
    aa = mul(a,a)
    delta = s/n
    zeta = delta*delta
    L = B*B+zeta
    D0 = lin(aa,I,1,zeta)
    Y = lin(I,I,0,1/L.sqrt())
    R = lin(I,aa,B*B/(B*B+s*s),-1/(B*B+s*s))
    Z = lin(I,I,0,1/(B*B+s*s))
    power = 1
    while power*zeta < 2*D(n).ln()*L:
        Y = mul(Y,lin(I,mul(D0,mul(Y,Y)),D('1.5'),D('-.5')))
        Z = mul(Z,lin(I,R))
        R = mul(R,R)
        power *= 2
    out = mul(mul(aa,Z),lin(I,mul(a,Y)))
    return sum(out[i][i] for i in range(n))/2


def exact(x, s):
    return (x*x/(x*x+s*s)) if x > 0 else D(0)


def column(N, i, j):
    def entry(k,l):
        theta = pi/(2*N**3)
        return D(str(2*sin(k*theta*(i+.5))*sin(l*theta*(j+.5))/(pi*sqrt(k*k+l*l))))
    return [entry(k,l) for k,l in product(range(1,N*N+1),repeat=2)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def grids():
    N, d = 2, 16
    U = {(i,j):column(N,i,j) for i,j in product(range(2*N**3),repeat=2)}
    gram = matrix(d,lambda i,j:sum(v[i]*v[j] for v in U.values())/N**4)
    vals = [D(str((2*N/pi)**2/(k*k+l*l))) for k,l in product(range(1,5),repeat=2)]
    assert max(abs(gram[i][j]-(vals[i] if i==j else 0)) for i,j in product(range(d),repeat=2)) < D('1e-13')
    L = D(str(8/pi**2))*sum(1/D(i) for i in range(1,5))
    u, v = U[2,1], U[6,4]
    a = matrix(d,lambda i,j:3*u[i]*u[j]-2*v[i]*v[j])
    tr = 3*dot(u,u)-2*dot(v,v)
    det = -6*(dot(u,u)*dot(v,v)-dot(u,v)**2)
    lam = (tr+(tr*tr-4*det).sqrt())/2
    assert det < 0
    for s in map(D,['0.25','1','3']):
        flat = filter_trace(gram,16*L,s)
        mix = filter_trace(a,5*L,s)
        assert abs(flat-sum(exact(x,s) for x in vals)) <= 2/D(d)
        assert abs(mix-exact(lam,s)) <= 2/D(d)
        assert abs(mix-exact(lam,s)) < D('.002')
        if s == 1:
            assert abs(mix-exact(lam,s)-exact(lam-tr,s)) > D('.04')
    print('six grid filters passed, including the signed rank-two control')


def wells():
    # Integrate F(t)^2/t piecewise, keeping log(2) separate.
    inner = F(9,4)*F(1,2)**4
    outer = -1+F(1,2)**2+(1-F(1,2)**4)/4
    assert inner+outer == -F(3,8)
    # Independent midpoint integration of the field energy.
    m = 4096
    y = [(i+.5)/m for i in range(m)]
    val = sum(min(3*t*t,1-t*t)**2/t for t in y)/m
    assert abs(val-(log(2)-3/8)) < 1e-7
    gamma = sqrt((log(2)-3/8)/(2*pi))
    for beta in [-3,0,3]:
        for j in [17,31,61]:
            mass = 2.0**(-j)
            ell = (1/(gamma*j*mass))**2
            tau = beta/(j*mass*ell)
            a,b = mass*tau*ell, gamma*mass*sqrt(ell)
            p = (beta+sqrt(beta*beta+4))/(2*j)
            assert abs(tau) < 1 and abs(p*p-a*p-b*b) < 1e-14
            assert abs(p-max(a,0)) > .001
    # Exact counts distinguish strict thresholds including ties.
    for k in [4,9,16,25,36]:
        for q in [1,2,4]:
            # s=1/k, p_j=j^(-q/2)
            t = sum(j**q < k*k for j in range(1,k*k+1))
            assert t == {1:k*k-1,2:k-1,4:int(sqrt(k))-1}[q]
    print('radial energy, nine signed blocks and fifteen strict counts passed')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    grids()
    wells()
    print('finite checks passed')
