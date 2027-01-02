"""Small numerical sanity checks. The limit theorem uses no numerical data."""
from math import sqrt, log, sin, cos, asin, pi, exp
import cmath
def H(p):return -sum(q*log(q) for q in p)
def rotate(p,z):
    x,y=sqrt(p[0]),sqrt(p[1])
    return ((x*cos(z)-y*sin(z))**2,(x*sin(z)+y*cos(z))**2,p[2])
def test(p,gibbs):
    c=2*sqrt(p[0]*p[1])*log(p[0]/p[1])
    m=p[1]+2*p[2]
    beta=log(p[0]/p[1])
    k=m/(c*beta)
    print('Gibbs' if gibbs else 'Non-Gibbs','rate slope %.8f'%c,'first calibration %.8f'%k)
    assert abs((H(rotate(p,1e-6))-H(rotate(p,-1e-6)))/2e-6-c)<1e-8
    errors=[]
    for N in (64,256,1024,4096):
        err=0.
        for i in range(-10,11):
            s=i/10
            read=(p[0]-p[1])*sin(2*s/sqrt(N))
            recon=sqrt(N)*asin(read/(p[0]-p[1]))/2
            assert abs(recon-s)<1e-12
            err=max(err,abs(N*(H(rotate(p,s/N))-H(p))-c*s))
        errors.append(err)
    assert all(u>3*v for u,v in zip(errors,errors[1:]))
    print('max fixed-window clock errors',' '.join('%.3g'%x for x in errors))
    # With B=|i><j| and A=B, F has amplitude p_j and R amplitude p_i.
    res=[]
    for i,j in [(0,1),(1,2),(0,2)]:
        lam=-m*(i-j)/c
        q=0j
        for n in range(-2000,2001):
            t=n/200.
            g=lambda z:cmath.exp(-z*z)/sqrt(pi)
            q+=(p[i]*g(t-.3)-p[j]*g(t-.3+1j/k))*cmath.exp(1j*lam*t)/200
        exact=abs(p[i]-p[j]*exp(lam/k))*exp(-lam*lam/4)
        assert abs(abs(q)-exact)<1e-10
        res.append(abs(q))
    assert res[0]<1e-10 and (max(res)<1e-10)==gibbs
    print('Gaussian residuals',' '.join('%.3g'%r if r>1e-10 else '<1e-10' for r in res))
test((4/7,2/7,1/7),True)
test((1/2,1/3,1/6),False)
