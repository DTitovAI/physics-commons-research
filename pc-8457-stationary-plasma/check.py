"""Internal consistency tests. No numerical assertion about the infinite gas."""
import itertools
from math import sin, cos, exp, log, pi, sqrt, fsum, dist
assert __debug__
rho, beta = 0.33, 0.8
points = list(itertools.product((-0.5, 0.5), repeat=3))
def one(p):
    x,y,z = p
    return 2*pi*rho/3*(x*x+y*y+z*z) + 1.3*x - y*z + 2*(x*x-z*z)
def g(p,q):
    return 1/dist(p,q)
def energy(X):
    return sum(map(one,X))+sum(g(p,q) for p,q in itertools.combinations(X,2))
def field(X,y):
    return one(y)+sum(g(y,q) for q in X)
maximum = 0
for n in (1,2,3,4):
    lhs, rhs, slack, wrong = 0,0,0,0
    for X in itertools.combinations(points,n):
        h = energy(X)
        prob = exp(-beta*h)
        F = {p:field([q for q in X if q!=p],p) for p in X}
        c = log(sum(exp(beta*v) for v in F.values())/len(points))/beta
        assert abs(sum(exp(beta*(v-c)) for v in F.values())-len(points))<1e-10
        for y in points:
            if y in X:
                continue
            phi = field(X,y)
            slack += prob*len(points)*exp(-beta*(phi-c))
            for p in X:
                Y = tuple(q for q in X if q!=p)+(y,)
                drop = h-energy(Y)
                maximum = max(maximum,abs(drop-(F[p]-phi+g(p,y))))
                lhs += prob*exp(beta*drop)
                rhs += prob
                wrong += prob*exp(beta*(F[p]-phi))
    assert abs(lhs/rhs-1)<1e-12 and slack<rhs and abs(wrong/rhs-1)>0.1
    print('Sites 8, occupied',n,'move ratio %.10f, lower expression %.10f' % (lhs/rhs,slack/rhs))
assert maximum<1e-12
print('Maximum move error %.3g' % maximum)
# Newton ball average from angular shell formula at off-centre distance r.
def mean(r):
    if r>=4:
        return 1/r
    return 3/64*(r*r/3+(16-r*r)/2)
def midpoint(f,n=12000):
    return fsum(f((i+0.5)/n) for i in range(n))/n
for r in (0.1, 0.75, 1.25, 2, 3, 4, 5):
    check = midpoint(lambda u: 3*u*u/max(r,4*u))
    assert abs(mean(r)-check)<2e-8
    if r<=2:
        assert 1/r-mean(r)>=1/8
print('Newton defect at distance 2:',1/2-mean(2))
# Smooth periodic voltage W = cos(x), Z = rho + cos(x)/(4*pi).
# At a sublevel, the integral of rho-Z must be nonnegative.
for t in (0, 0.25, 0.5, 0.95):
    low = midpoint(lambda u: -cos(2*pi*u)/(4*pi) if cos(2*pi*u)<=t else 0, 80000)
    assert low > 0 and abs(low-sqrt(1-t*t)/(4*pi*pi))<4e-6
    print('Sublevel %.2f signed integral %.8f' % (t,low))
# Integrate a plane wave by slicing the ball, independently of the transform formula.
for a in (0.01,0.7,pi,7.3,10*pi,60.0):
    direct = a*a/4*2*midpoint(lambda z: (1-z*z)*cos(a*z),120000)
    formula = sin(a)/a-cos(a)
    assert abs(direct-formula)<2e-7 and abs(formula)<=2
    print('Ball multiplier R|k| %.6g: %.9f' % (a,direct))
