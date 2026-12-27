"""Numerical consistency checks only. No time integration, no external modules."""
from math import cos, sin, pi, exp, sqrt, log1p, fsum
from cmath import exp as phase
assert __debug__

def add(*terms):
    out={}
    for c,p in terms:
        for n,z in p.items():
            out[n]=out.get(n,0)+c*z
    return out

def product(p,q):
    r={}
    for i,a in p.items():
        for j,b in q.items():
            r[i+j]=r.get(i+j,0)+a*b
    return r

def field(N):
    return {j:c for k,v in [(1,0.3+0.14j),(2,-0.11+0.31j),(N,0.07-0.087j)]
            for j,c in [(k,v),(-k,v.conjugate())]}

def values(p,n):
    a=[p.get(0,0).real]*n
    for k,c in p.items():
        if k<=0: continue
        x,y=2*c.real,-2*c.imag
        for i in range(n):
            theta=2*pi*k*i/n
            a[i]+=x*cos(theta)+y*sin(theta)
    return a

def flux_test(L,N,s,n=4096):
    # F(u)=u^2/2+u^4/20. Differentiate P_s F(u) in s directly.
    def heat(p,d=0):
        return values({j:c*exp(-s*(j/L)**2)*(1j*j/L)**d for j,c in p.items()},n)
    u=field(N)
    square=product(u,u)
    fu=add((0.5,square),(0.05,product(square,square)))
    z,w,g,h=[heat(u,j) for j in range(4)]
    f,l,b=heat(fu),heat(fu,2),heat(square)
    eps=0.24/L
    direct=[]; terms=[]; loss=[]; margin=[]
    for a,v,r,t,K,M,Q in zip(z,w,g,h,f,l,b):
        R=K-0.5*a*a-0.05*a**4
        Rs=M-(a+0.2*a**3)*r
        q=sqrt(eps**2+v*v)
        phi=q-eps
        # Integral of phi from 0 to v
        import math
        capital=(v*q+eps**2*math.asinh(v/eps))/2-eps*v
        direct.append(-phi*M)
        dv=Rs*phi+R*v*t/q
        remainder=(1+0.6*a*a)*v*(v*phi-2*capital)
        curvature=R*eps**2*r*r/q**3
        terms.append(-0.5*(dv+remainder+curvature))
        loss.append(curvature/2)
        margin.append(Q-a*a-2*s*(v*v+s*r*r+2*s*s*t*t/3))
        assert R>=-1e-12 and remainder>=-1e-12
    norm=max(fsum(map(abs,direct)),1e-20)
    gap=abs(fsum(direct)-fsum(terms))/norm
    assert gap<1e-8 and min(margin)>-1e-11
    return gap,fsum(loss)/norm

def peak_test(L,N,n=4096):
    # Locate a stationary scale for the spatial ensemble. No maximization
    # by the program is necessary for the proof.
    p=field(N)
    def profile(s):
        def get(d):
            return values({i:c*(1j*i/L)**d*exp(-s*(i/L)**2) for i,c in p.items()},n)
        return get(1),get(2),get(3)
    def der(s):
        v,r,t=profile(s)
        return fsum(abs(x)*x*(x+3*s*y) for x,y in zip(v,t))
    left=0.0
    right=L*L
    assert der(left)>0 and der(right)<0
    for _ in range(44):
        s=(left+right)/2
        if der(s)>0: left=s
        else: right=s
    v,r,t=profile(s)
    J=fsum(abs(x)**3 for x in v)
    B=s*fsum(abs(x)*y*y for x,y in zip(v,r))/J
    C=s*s*fsum(abs(x)*y*y for x,y in zip(v,t))/J
    assert abs(B-1/6)<2e-5 and C>=1/9-3e-5
    return B,C

def window_test(n=2048):
    # (W) holds for any probability filter. Use fixed symmetric quadrature,
    # and a small floor to make the positive covariance term visible.
    h=0.25
    K=0.16
    nodes=[(i/8*h,(1-(i/8)**2)**2) for i in range(-7,8)]
    norm=fsum(weight for y,weight in nodes)
    p=field(9)
    # Compute v_t and R_t by differentiating the field, without (W).
    def spatial(d,x):
        return 2*fsum((c*(1j*j)**d*phase(1j*j*x)).real for j,c in p.items() if j>0)
    direct=[]; predicted=[]; defect=[]
    for i in range(n):
        sample=[]
        for y,weight in nodes:
            x=2*pi*i/n+y
            a,b,c,d,e,f=(spatial(j,x) for j in range(6))
            sample.append((weight/norm,a,b,-a*b-c-e,-b*b-a*c-d-f,-c-e))
        def avg(func):return fsum(row[0]*func(*row[1:]) for row in sample)
        U,v,ut,vt,F=[fsum(row[0]*row[j] for row in sample) for j in range(1,6)]
        R=avg(lambda a,*_:(a-U)**2)
        Z=R+K*K
        Rt=2*avg(lambda a,b,c,*_:(a-U)*(c-ut))
        direct.append(vt*log1p(R/(K*K))/2+v*Rt/(2*Z))
        q=avg(lambda a,b,*_:(a-U)*b)
        raw=avg(lambda a,b,c,d,f:(a-U)*f-(a-U)**2*b)
        predicted.append((v*raw+q*q-q*F)/Z)
        defect.append(q*q/Z)
    size=fsum(map(abs,direct))
    err=abs(fsum(direct)-fsum(predicted))/size
    assert err<1e-9 and fsum(defect)>1e-7*size
    return err,fsum(defect)/size

for L,N in ((1,3),(2.7,7),(23,9)):
    err,loss=flux_test(L,N,0.061*L*L)
    B,C=peak_test(L,N)
    assert loss>1e-5
    print("L=%g peak sJ1/J=%.5f s^2 J2/J=%.5f flux identity passed, deleted term %.5f"%(L,B,C,loss))
err,loss=window_test()
print("window identity passed, deleted term %.5f"%loss)
print("defects normalized by the sum of absolute direct terms")
