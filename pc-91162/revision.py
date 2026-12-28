"""PC-91162 §10. Direct check of the upper construction and prefix cost."""
from math import exp, expm1, asinh, sqrt, log, fsum, isclose
T=log(2)
def d(t):return 2*exp(-t)
def S(t):return asinh(6/d(t))
def B(t):return exp(-S(t))*expm1(t)
def density(t):
    p=6/sqrt(36+d(t)**2)
    return d(t)**2*exp(-S(t))*(p+(1-p)*exp(t))
def midpoint(f,n=100000):
    return T/n*fsum(f((i+.5)*T/n) for i in range(n))
H=midpoint(density)
H2=d(T)**2*B(T)+2*midpoint(lambda t:d(t)**2*B(t))
old=7/(3*(sqrt(37)+6))
print('prefix integral, by parts, withdrawn value',H,H2,old)
assert abs(H-H2)<1.e-10 and H<old
def layout(m):
    h=T/m
    intervals=[]
    costs=[]
    for j in range(m):
        a,c=j*h,(j+1)*h
        t=a
        for lo,hi in [(S(a),S(c)),(S(c)-c,S(a)-a)]:
            lo-=2*h
            hi-=2*h
            assert 0<lo<hi<S(t)
            intervals.append((lo,hi))
            costs.append(d(t)**2*exp(-hi)*(-expm1(lo-hi)))
            t+=hi-lo
        assert isclose(t,c,abs_tol=1e-14)
    intervals.sort()
    for previous,following in zip(intervals,intervals[1:]):
        assert previous[1]<=following[0]+1.e-14
    return fsum(costs)
for m in [128,512,10000,40000]:
    cost=layout(m)
    print('facets',2*m,'point delay',cost,'difference from prefix integral',cost-H)
    assert H<cost
    if m>=10000:assert cost<old
print('These floating-point checks illustrate the analytic argument only.')

