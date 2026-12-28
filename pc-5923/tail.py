"""Numerical cross-check of the short-duration part of the exponential moment.
Use one fixed wave number. All logs in the asymptotic are natural logs."""
from math import pi,exp,log,cos,sqrt,sin,gamma,expm1,fsum

def phase_deficit(y):
    if abs(y)<.15:return y*y*(1/40-y*y*(1/4480-y*y/967680))
    return 1-24*(sin(y/2)-y*cos(y/2)/2)/y**3

def integrate(zeta,beta,n):
    # x = sqrt(zeta) k R d, y = sqrt(zeta) phase measured from the maximum
    # Evaluate on a fixed scaled rectangle. Contributions outside the rectangle
    # are omitted in this diagnostic, not in the proof.
    ys=[2*sin(5*(i+.5)/n/sqrt(zeta))**2 for i in range(n)]
    vals=[]
    for i in range(n):
        x=60*(i+.5)/n
        a=phase_deficit(x/sqrt(zeta))
        vals.append(x**(beta-1)*fsum(exp(-zeta*(a+(1-a)*b)) for b in ys))
    return fsum(vals)*60*10/(pi*n**2)

for beta in (4,8):
    c=(beta+1)/2
    h=.00075*beta/(beta-1)
    C0=40**(beta/2)*gamma(beta/2)/(2*sqrt(2*pi))
    C=beta*C0*fsum((2*pi*m*h/640)**(-beta)/8 for m in range(1,9))
    print('beta, C, Hstar(nu=0), slope offset Hstar-beta',beta,C,
          log(expm1(1)*beta**c/C),log(expm1(1)*beta**c/C)-beta)
    for zeta in (100.,1000.,10000.):
        ratio=integrate(zeta,beta,256)/C0
        print('tilt, ratio to predicted constant',zeta,ratio)
    assert abs(ratio-1)<.002
    # Wrong small-frequency coefficient 1/20 instead of 1/40
    assert abs(2**(beta/2)*ratio-1)>2
    assert abs(integrate(10000,beta,512)/C0-ratio)<1e-5
    # An angular weight tests the eigenvalue criterion independently.
    for nu in (0.,.005,.2):
        r=1.
        p=exp(-nu)
        q=exp(-r)
        jump=expm1(r+nu)
        H=log(jump*beta**c/C)
        print('nu and predicted relative cost at A=1',nu,H-log(expm1(r)*beta**c/C))
        assert abs(q*p*(1+C*exp(H)/beta**c)-1)<1e-12
        assert q*p*(C*exp(H)/beta**c)<.75
        a,J=100,100000
        avg=1+a/(2*J+1)
        assert q*(p+(1-p)*avg)<1
        assert q*(1+jump*exp(-.02))*(p+(1-p)*avg/(1+a))<1
        assert q*p*(1+jump*exp(.02))>1
print('OK')
