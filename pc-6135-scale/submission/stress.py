"""Independent floating-point diagnostics, not part of the interval or analytic proof."""
import math as m
import cmath as cm
from collections import Counter

def test(ok):
    if not ok:
        raise ArithmeticError("diagnostic failed")

def gamma(z):
    # Stirling at shifted complex argument, used only for diagnostic quadrature.
    factors=1
    while z.real<22:
        factors*=z
        z+=1
    l=(z-.5)*cm.log(z)-z+.5*m.log(2*m.pi)
    l+=1/(12*z)-1/(360*z**3)+1/(1260*z**5)-1/(1680*z**7)+1/(1188*z**9)
    return cm.exp(l)/factors

L=2*m.pi/m.sqrt(3)
shell=Counter(i*i+i*j+j*j for i in range(-10,11) for j in range(-10,11)
              if 0 < i*i+i*j+j*j <= 60)
def theta(u):
    if u>=2:
        e=[(u*n,k*m.exp(-u*n)) for n,k in shell.items()]
        return m.fsum(x for z,x in e),m.fsum(z*x for z,x in e)
    v=L**2/u
    e=[(v*n,k*m.exp(-v*n)) for n,k in shell.items()]
    return L/u*(1+m.fsum(x for z,x in e))-1,L/u*(1+m.fsum((1-z)*x for z,x in e))

# Compare both formulae with direct lattice counting near the switch.
for u in (.125,.5,1.99,2,2.01,5):
    e=[u*(i*i+i*j+j*j) for i in range(-45,46) for j in range(-45,46) if i or j]
    a,b=theta(u)
    test(abs(a-m.fsum(m.exp(-z) for z in e))<1e-11)
    test(abs(b-m.fsum(z*m.exp(-z) for z in e))<1e-11)
print("Two theta formulae agree with a direct lattice count at 6 arguments.")

def profiles():
    for a in [1.25,1.375,1.50]:
        R=m.gamma(a)/gamma(a-2j)
        yield ("log %.3f"%a,
               lambda t,a=a,R=R: m.exp(-t)*t**(a-1)/m.gamma(a)*(2+(R*cm.exp(-2j*m.log(t))).imag),
               lambda y,a=a: (2+m.sin(2*m.log(1+y)))/(1+y)**a)
    R=m.gamma(1.5)/gamma(1.5-1j)
    yield ("signed 3",
           lambda t,R=R: m.exp(-t)*m.sqrt(t)/m.gamma(1.5)*(1+4/3*(R*cm.exp(-1j*m.log(t))).real),
           lambda y: (1+4/3*m.cos(m.log(1+y)))/(1+y)**1.5)
    yield ("soft 4",lambda t: m.sin(m.pi*t)/m.pi,lambda y:1/(y*y+m.pi**2))

def sample(step):
    grid=[m.exp((j+.5)*step) for j in range(-round(160/step),round(6/step))]
    xs=[.25,1,3,64]
    records=[]
    for name,h,f in profiles():
        vals=[h(t) for t in grid]
        error=max(abs(step*m.fsum(t*v*m.exp(-t*y) for t,v in zip(grid,vals))-f(y))
                  for y in xs)
        test(error<1e-10)
        records.append((name,f,vals))
    for d in (.75,1,1.4):
        th,pr=zip(*(theta(d*d*t) for t in grid))
        core=[t**5/120 for t in grid]
        mp=m.fsum(t*v*w for t,v,w in zip(grid,core,pr))
        # Each configuration is freely specified in physical coordinates.
        sets=[[(0.,0.)],[(0.,0.),(1.2*d,0.)],[(0.,0.),(.9*d,.15*d),(.6*d,1.05*d)],
              [(d*(i+.5*j),d*m.sqrt(3)*j/2) for i in range(4) for j in range(5)],
              [(i*d,j*d) for i in range(4) for j in range(4)]]
        q=[t*w for t,w in zip(grid,pr)]
        test(all(b<=a*(1+1e-14) for a,b in zip(q,q[1:])))
        for name,f,v in records:
            # Force stationarity of the residual interaction by solving for its core.
            a=m.fsum(t*z*w for t,z,w in zip(grid,v,pr))/mp
            test(a>0)
            w=[step*t*(a*s-z) for t,s,z in zip(grid,core,v)]
            x=0.
            peak=0.
            low=0.
            for s,p in zip(w,pr):
                x-=s*p
                peak=max(peak,x)
                low=min(low,x)
            test(peak>0 and abs(x)<1e-10*peak and low>=-1e-10*peak)
            bulk=m.fsum(s*val for s,val in zip(w,th))/2
            test(bulk<0)
            for xy in sets:
                ys=[(x-i)**2+(y-j)**2 for k,(x,y) in enumerate(xy) for i,j in xy[:k]]
                gap=m.fsum(a*y**-6-f(y) for y in ys)-len(xy)*bulk
                test(gap>0)
            yield name,d,a,bulk

v=list(sample(.004))
w=list(sample(.002))
test(len(v)==len(w)==15)
err=max(abs(b[i]-a[i]) for a,b in zip(v,w) for i in (2,3))
test(err < 1e-9)
print("15 profile/scale combinations at each grid, 5 free configurations each.")
print("Tested inverse transforms, pressure, nonnegative prefixes and excesses.")
print("Grid doubling: maximum absolute change in core or bulk below 1e-9.")
print("PASS diagnostics only. Finite samples do not certify continuous signs.")
