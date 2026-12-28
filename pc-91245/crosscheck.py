"""Separate diagnostics: analytic constants, admittance, direct physical time."""
from fractions import Fraction as F
from math import pi,cos,sin,sqrt

# Exact conservative chord and phase bounds using elementary enclosures.
P=F(314159,100000)
Q=F(314160,100000)
f=[F(v,1000) for v in (1000,703,595,533,490)]
assert all(f[i]**3*(1+3*P*i/5)>=1 for i in range(5))
# The sine differences on successive quarter intervals are c,1-c,c-1,-c.
a,b=F(141421,200000),F(141422,200000)
C=f[0]+f[4]+sum((f[i+1]-f[i])*w for i,w in enumerate((4*a/Q,4*(1-b)/Q,4*(a-1)/P,-4*b/P)))
assert C<F(1245,1000)
assert Q**5*(C/(2*P)+F(409,10000))**4<1
assert 4*2*a*(4+4*F(49,100)**3)*F(396,10000)>1
assert F(72,100)**4+F(42,10)*(F(386,4000)**2)<1/Q
assert F(42,10)*F(386,1000)**2<4*F(72,100)**3*F(43,100)
assert F(23,100)**2*3*64>Q*Q
print("PASS: chord integral, odd bound, and mean constants")

for c,L in [(1e-5,[(1e5,60),(.001,1e-5)]),(1,[(.1,10),(.1,5)]),(.5,[(2,3)])]:
    def Y(z):return c*z+sum(g*z/(z+r) for r,g in L)
    A,B=Y(1j).real,Y(1j).imag
    d,t=A/abs(Y(1j)),B/abs(Y(1j))
    for n in [1,2,3,5,23,51,103,281,10001]:
        W=(B/Y(1j*n)+1j/n)/d
        assert abs(W-t*(1+n**(-2))/2-1j*d/n) <= t*(1-n**(-2))/2+1e-8
print("PASS: direct transfer samples including repeated and disparate rates")

def moment(c,L):
    # Fourth-order time integration, no inverse-admittance iteration.
    x=[.75]*(1+len(L))
    N=512
    step=2*pi/N
    def rhs(t,X):
        T=X[0]
        return [max(0.,cos(t))/c-T**4/c-sum(g*(T-X[i+1])/c for i,(r,g) in enumerate(L))]+[r*(T-X[i+1]) for i,(r,g) in enumerate(L)]
    def add(a,h):return [u+h*v for u,v in zip(x,a)]
    for j in range(600):
        old=x[:];J=0.
        for k in range(N):
            t=k*step
            J+=x[0]**4*sin(t)/N
            a=rhs(t,x)
            b=rhs(t+step/2,add(a,step/2))
            z=rhs(t+step/2,add(b,step/2))
            m=rhs(t+step,add(z,step))
            x=[v+step*(r+2*s+2*t1+l)/6 for v,r,s,t1,l in zip(x,a,b,z,m)]
        if max(abs(u-v) for u,v in zip(old,x))<1e-11:return J
    raise RuntimeError
for c,L in [(4,[(.5,.02)]),(3,[(1,2)]),(7,[(.25,1),(3,10)]),(.5,[(.1,4.1)])]:
    A=sum(g/(1+r*r) for r,g in L)
    B=c+sum(r*g/(1+r*r) for r,g in L)
    diff=moment(B,[])-moment(c,L)
    bound=A/(10*B**2*sqrt(A*A+B*B)) if B>=4 else B/1000
    assert diff>bound
    print("time-domain diagnostic A %.6f B %.6f gap %.8f bound %.8f"%(A,B,diff,bound))

