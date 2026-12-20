"""Small exact tests followed by floating-point diagnostics. Run in this directory."""
from fractions import Fraction as F
from itertools import product
from runpy import run_path

assert __debug__
# Regression and fresh interpolation from the rational functions in review 3529.
run_path('prefix_control.py',run_name='__main__')
# After clearing the indicated factors these are polynomials of degree <=6.
C0=(2,46,367,1380,2612,2318,699)
C1=(14,174,884,2320,3234,2146,444)
for z in range(7):
    b=F(z,1+2*z)
    k=1+b
    den=(1-b)*k**3
    m=4*(1-b)*k-den-2*b*(1-b)+4*b*b*(1-b)*k
    n=4*k+2*(1-b)
    left=(4+3*b+b*b)*(1-b)-4*b*k
    right=2*(1-b)-4*b*k
    for endpoint,co in [(left,C0),(right,C1)]:
        assert (1+2*z)**6*(m*n-endpoint**2)==sum(v*z**i for i,v in enumerate(co))
        assert min(co)>0
print('Two degree-six prefix inequalities verified over the rationals.')

# Bound in (8) reduces to a positive quadratic.
for i in range(1,101):
    den=(i+F(1,2))*(4*i+6)
    assert F(3,10)*den-i*(i+3)==F(1,10)*(2*i*i-6*i+9)>0
print('Beta-weight lower estimate checked at 100 indices.')

# Exact small transport. A unit departing cell i arrives at i+k(i)-1.
# Include an extra marked terminal block to collect the last arrivals.
for sizes in product(range(1,6),repeat=3):
    low=[F(i*i+1,17) for i in range(sum(sizes))]
    high=[F(0)]*(len(low)+max(sizes))
    start=0
    for k in sizes:
        for i in range(start,start+k):
            high[i+k-1]+=low[i]
        start+=k
    start=0
    T=2*sum(low)
    for k in sizes+(max(sizes),):
        Dsum=sum(high[:start+k])
        D=T*Dsum/(T-Dsum)
        A=4*sum(low[:start+1])
        H,B=A/(3*T),D/(3*T)
        assert Dsum<=A/4 and 4*(1-H)*B<=H*(1-B)
        start+=k
    assert sum(high)==T/2 and D==T
print('125 block patterns verified for mass, the marked cuts and the spectral prefix test.')
# Negative control. Removing the delay puts three units on the wrong
# side of a cut for one four-cell block with constant departure mass.
T=8
Fbad=4
D=F(T*Fbad,T-Fbad)
H,B=F(4,3*T),D/(3*T)
assert 4*(1-H)*B>H*(1-B)
print('Control without transport fails the spectral prefix condition as expected.')
run_path('evaluate.py',run_name='__main__')


# Test (16) against the objective as posed. Use a compact nonstationary
# trial. Compare to its actual high interpolant, avoiding stationarity.
from math import pi,sqrt
def sample(H):
    h=1/H
    n=H**3
    # Gamma(i+1/2)/Gamma(i+1). Only the end segments enter.
    g={0:sqrt(pi)}
    val=g[0]
    for i in range(1,H+1):
        val*=(i-.5)/i
        g[i]=val
    if H<=192:
        for i in range(H+1,n+1):
            val*=(i-.5)/i
            if i>=n-H-4:g[i]=val
    else:
        # At n=768^3 and larger initialize the backward recurrence
        # by a two-correction gamma ratio asymptotic, for speed only.
        g[n]=(1-1/(8*n)+1/(128*n*n))/sqrt(n)
        for i in range(n,n-H-4,-1):g[i-1]=g[i]*i/(i-.5)
    def lossweight(i):
        return 1/(sqrt(h)*(i+.5)*g[i])
    zprev=0.
    low=0.
    a=[]
    for i in range(H):
        x=(i+1)*h
        b=x**3*(10-15*x+6*x*x)
        Z=6*x*(1-x)/(1+b)
        z=sqrt(sqrt(h)*g[i])*Z
        a.append(sqrt(h)*(z+zprev)**2/(4*g[i]))
        low+=lossweight(i)*z*z
        zprev=z
    out=[]
    for delay in [1,2]:
        f=[0.]*delay+a
        T=2*sum(f)
        D=[0.]
        pref=0.
        for v in f:
            pref+=v
            D.append(T*pref/(T-pref))
        dx=[g[n-j]/sqrt(h) for j in range(len(f))]
        steps=[sqrt(dx[j]*(D[j+1]-D[j])) for j in range(len(f))]
        s=sum(steps)
        U=s
        x=0.
        loss=low
        cost=0.
        for j,u in enumerate(steps):
            if j:loss+=lossweight(n-j)*U**2
            cost+=dx[j]*(U**2-U*u+u*u/3)
            inc=D[j+1]-D[j]
            if inc:
                assert x>0
                # dPhi/x integrated on this cell by composite Simpson.
                acc=0.
                for l in range(65):
                    y=l/64
                    q=1 if l in [0,64] else (4 if l%2 else 2)
                    acc+=q*(T/(T+D[j]+inc*y))**2/(x+dx[j]*y)
                cost+=inc*acc/192
            U-=u
            x+=dx[j]
        out.append((loss-cost)/(h*s*s))
    return out
def trial_c(x):
    return 36*((1-x)/(1+x**3*(10-15*x+6*x*x)))**2
J=65536
integral=sum(trial_c((i+.5)/J) for i in range(J))/J
print('Nonstationary trial, (loss - interpolant cost)/h, delays 1 and 2')
pred=[-.5+(d+.25)*integral for d in [1,2]]
print('Predicted',*(format(v,'.6f') for v in pred))
for H in (24,48,96,192,768,3072,12288,49152):
    values=sample(H)
    print('H',H,*(format(v,'.6f') for v in values))
