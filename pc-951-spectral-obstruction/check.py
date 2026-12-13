"""Exact finite Fourier tests and a non-rigorous convergence diagnostic for Part II."""
from fractions import Fraction as Q
from math import gamma

def trunc(m,e):
    r=[Q(0)]*(m+2)
    r[m]=Q(1)
    for j in range(m,0,-1):
        r[j-1]=r[j+1]+2*e*(1+j*j)*r[j]
    z=e*r[0]+r[1]
    r=[v/z for v in r]
    q={n:r[abs(n)]*(-1 if n>0 and n%2 else 1) for n in range(-m-1,m+2)}
    for j in range(-m,m+1):
        assert e*(1+j*j)*q[j]+(q[j-1]-q[j+1])/2==int(j==0)
    assert all(r[j]>=r[j+2]>=0 for j in range(m))
    assert e*sum((1+j*j)*v*v for j,v in q.items())==r[0]
    # U=a=1 and B^2=1/||q||^2
    B2=1/sum(v*v for v in q.values())
    visc=e/2+e*B2*sum((1+j*j)*v*v for j,v in q.items())/2
    assert visc==e/2+B2*r[0]/2
    assert Q(1,2)+B2*sum(v*v for v in q.values())/2==1
    assert q[m+1]==q[-m-1]==0
    return r[0],visc

def diag(k):
    # h=1/k, epsilon=h^3. Backward ratios avoid large intermediate values.
    m=10*k
    e=k**(-3)
    t=[0.]*(m+2)
    for j in range(m,0,-1):
        t[j]=1/(t[j+1]+2*e*(1+j*j))
    r0=1/(e+t[1])
    r=r0
    mass=r*r
    for j in range(1,m+1):
        r*=t[j]
        mass+=2*r*r
    return r0,mass/k,k*(e/2+r0/(2*mass))

if __name__=="__main__":
    if not __debug__: raise RuntimeError("enable assertions")
    for m in (1,2,3,4,7,12,15,31,48,64):
        for e in (Q(1,2),Q(1,8),Q(1,125),Q(1,2048),Q(1,1000000)):
            trunc(m,e)
    print("50 finite systems: all signed Fourier equations, parity, energy, rms and work exact")
    for k in (4,8,16,32,64):
        z,d=trunc(10*k,Q(1,k**3))
        r,m,t=diag(k)
        assert abs(float(z)-r)<1e-12 and abs(float(k*d)-t)<1e-12
    print("Five floating replays cross-checked against exact arithmetic")
    print("Diagnostics only. U=a=1, nu=k^-3, truncation 10 k")
    print("   k    r0           h||q||^2      D/h")
    for k in (4,8,16,32,64,128,512,2048,8192):
        print("%5d   %.9f  %.9f   %.9f"%(k,*diag(k)))
    mass=2*(1.5)**(1/3)*gamma(1/3)/3
    print("limit   1.000000000  %.9f   %.9f"%(mass,1/(2*mass)))
