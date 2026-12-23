"""Exact interval examples for the safe-side rule, then numerical stress tests."""
from fractions import Fraction as Q
from itertools import product
import numpy as np

h = Q(1,16)
grid = (-1,-2,-3,-4)

def polyrow(x):
    def entry(j):
        v = Q(1)
        for k in grid:
            if k != j:
                v *= (x-k)/Q(j-k)
        return v
    return [entry(j) for j in grid]

def drill(kind, origin):
    def f(t,r):
        if kind=='fold':
            return -h*(1+r)*t + (1+3*r*r)*t*t
        return -h*h*(1+r)*t + (3+r)*h*t*t-t**3
    obs = [[f(h*i,origin+h*j) for j in grid] for i in grid]
    # Each sample has t<0 and the whole negative side flows to 0.
    assert min(min(row) for row in obs)>0
    def pred(t):
        return sum(c*d*obs[i][j] for i,c in enumerate(polyrow(t/h))
                   for j,d in enumerate(polyrow(Q(0))))
    assert all(pred(i*h/5)==f(i*h/5,origin) for i in range(-10,11))
    assert sum(abs(v) for v in polyrow(Q(0)))==15
    eps = Q(1,10**16)
    u,du = 4320*eps,2160*eps/h
    eta = h/10000
    if kind=='fold':
        lam = h*(1+origin)
        lo = hi = (1+origin)/Q(1+3*origin**2)
        alpha = 1+3*origin**2
        beta = 0
        other = Q(1)
    else:
        lam = h*h
        lo,hi = Q(38196,100000),Q(38197,100000)
        assert 1-3*lo+lo*lo>0>1-3*hi+hi*hi
        alpha,beta = 3*h,-1
        other = Q(1,2)
        assert 1-Q(1,2)/(3-hi)>other
    a,b = h*(lo-Q(1,1000)),h*(hi+Q(1,1000))
    Z,k = 2*h,Q(1,100000)
    # F = -lambda t (1-t/r) times a factor >= other up to b+kZ.
    assert b+k*Z <= 2*h and a>2*eta+k*Z
    if kind=='cusp':
        assert b+k*Z<h/2
    assert lam*eta*min(1-a/(h*lo),b/(h*hi)-1)*other>u
    delta_rate = 2*abs(alpha)*eta + 3*abs(beta)*eta**2 + du
    assert delta_rate<lam/100
    gamma = Q(13,5)
    left,right = (a-2*eta-k*Z)/gamma,(b+eta+k*Z)/gamma
    assert 0<left<=h*lo/gamma<=h*hi/gamma<=right<Z
    assert right-left<h/1000
    print(kind,origin,"distance in",left,right,"rate in",lam-delta_rate,lam+delta_rate)
    return left,right,lam-delta_rate,lam+delta_rate

f0,f1 = drill('fold',0),drill('fold',1)
assert f1[1]<f0[0] and f1[2]>f0[3]
drill('cusp',0)
print("PASS: exact safe probes at two correlated drivers, tilted distance and reversed trends")

# Cubic design in two states and two controls. Rows have rank loss.
powers = [p for p in product(range(4),repeat=4) if sum(p)<=3]
def row(t,y,a,b):
    return np.array([t**i*y**j*a**k*b**l for i,j,k,l in powers])
X = np.array([row(t/4,y/4,r/4,r/4) for t,y,r in product(grid,repeat=3)])
assert np.linalg.matrix_rank(X)==20<len(powers)
projection = np.linalg.pinv(X)@X
assert np.linalg.norm(row(1.,.5,0.,0.)@(np.eye(len(powers))-projection))<1e-10
assert np.linalg.norm(row(1.,.5,0.,1.)@(np.eye(len(powers))-projection))>.1
print("PASS: rank 20 of 35, requested row recoverable only on the tested driver line")
# Two-way coupling changes the leading coefficient, even as scale decreases.
for a in (1/8,1/32,1/128):
    # t' = -a^2 t + 3a t^2 - 2 t^3 + t y, y' = -y + t^2
    true = (3-np.sqrt(5))*a/2
    raw = a/2
    def dt(t,y):
        return -a*a*t+3*a*t*t-2*t**3+t*y
    assert abs(dt(true,true**2))<1e-12
    assert abs(dt(raw,raw**2)/a**3)>.1
print("PASS: eliminating the stable mode changes the cubic and the predicted saddle")
