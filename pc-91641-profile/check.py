"""Exact identities and deterministic finite tests, Python 3 standard library."""
from fractions import Fraction as Q
from math import exp, fsum, sin, floor
from cmath import exp as cexp

# Test the strict inverse, including integer boundaries, in a renewal model
# P(C>j)=1/(j+1), j >= 0. This is a test law, not the RWRE cycle law.
T=32
prob=[Q(0)]+[Q(1,j*(j+1)) for j in range(1,T+1)]
rows=[[Q(1)]+[Q(0)]*T]
for j in range(T+1):
    rows.append([sum((prob[v]*rows[j][t-v] for v in range(1,t+1)),Q(0))
                 for t in range(T+1)])
tests=0
for t in range(1,T+1):
    mass=[sum(rows[k][s]*Q(1,t-s+1) for s in range(t+1)) for k in range(t+1)]
    assert sum(mass)==1
    for h in range(2*t+1):
        z=Q(h,2)
        j=(h+1)//2
        assert sum(x for k,x in enumerate(mass) if k<z)==1-sum(rows[j][:t+1])
        assert sum(x for k,x in enumerate(mass) if k>z)==sum(rows[floor(z)+1][:t+1])
        tests+=1
print(tests,'strict inverse comparisons OK (auxiliary cycle law)')

# Integrating a block law truncated at h=U/2, then averaging, compared
# with moments from the triangular density. Express in units a=1.
for j in range(2,22):
    via_h=Q(1,2**(j-1)*(j-1)*j)
    direct=Q(1,2**(j-1)*(j-1))-Q(2,2**j*j)
    assert via_h==direct
assert Q(1,2**2*2*3)==Q(1,24)
print('20 cumulants from the two representations agree')

# Log characteristic exponents: piecewise tail evaluated two ways.
def integrate(f,r,N=18000):
    return sum(f(r*(j+.5)/N) for j in range(N))*r/N
def kernel(u,x):
    return (cexp(-1j*u*x)-1+1j*u*sin(x))/(x*x)
for u in [.2,1.,2.,5.]:
    cells=[(Q(1,4),0.),(Q(1,3),.5),(Q(5,12),2.)]
    per=sum(float(p)*integrate(lambda x:kernel(u,x),h) for p,h in cells if h)
    joint=integrate(lambda x:sum(float(p) for p,h in cells if h>x)*kernel(u,x),2.)
    assert abs(per-joint)<1.e-7
    if u==1:
        assert abs(joint.imag)<1.e-13
    comp=integrate(lambda x:(cexp(-1j*u*x)-1+1j*u*x)*(1-2*x)/x**2,.5)
    mix=integrate(lambda x:kernel(u,x)*(1-2*x),.5)
    drift=integrate(lambda x:(x-sin(x))*(1-2*x)/x**2,.5)
    assert abs(comp-mix-1j*u*drift)<1.e-9
print('sine compensation and sign for negative jumps OK')

# Use actual integer lengths; include a fraction of the next block.
for g in [.4,.5,.65]:
    err=[]
    for endpoint in [45,180]:
        m=int(endpoint**(1/g))
        ts=[int(exp(j**g)) for j in range(1,m+1)]
        ts.append(int(exp((m+1)**g))//3)
        n=sum(ts)
        w=m**(1-g)/g
        p=[t/n for t in ts]
        a=fsum(v*v*w for v in p)
        b=fsum(v*v*v*w*w for v in p)
        err.append(max(abs(a-.5),abs(b-1/3)))
        print('power',g,'blocks',m,'time-weighted moments of w_s t/n: %.5f %.5f'%(a,b))
    assert err[1]<err[0] and err[1]<.02

# A vanishing mass with fixed log moment: Q=exp(r) with probability
# D/r, otherwise Q=0. The all-time mixture uses h=U Q.
D=Q(3,2)
for r in [10,100,500]:
    p=float(D/r)
    h=exp(r)
    # Integral of log^+(h u) over 0<u<1.
    moment=p*(r-1+1/h)
    assert 0<float(D)-moment<=1.001*p
    print('long share %.6f, log-plus moment %.6f'%(p,moment))
print('finite identity checks complete; the limiting results use the proof')
