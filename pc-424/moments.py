"""Exact zeta combinations and a direct positive-integral check of the speed moments."""
from fractions import Fraction as F
from math import comb, factorial, pi, exp, expm1, sqrt
from functools import lru_cache
import json

from scipy.integrate import quad
from scipy.special import zeta as zeta_value


@lru_cache(maxsize=None)
def binomial_coefficients(d):
    """Polynomial binom(k+d-2,d-1) in ascending powers of k."""
    p=[F(1)]
    for i in range(d-1):
        old=p
        p=[F(0)]*(len(old)+1)
        for j,v in enumerate(old):
            p[j] += i*v/(i+1)
            p[j+1] += v/(i+1)
    return p


def coefficients(n):
    """Rationals for b_n times C divided by (2n+5)!."""
    angular=F(comb(2*n+4,n+2),4**(n+2))
    out={}
    for j in range(n+1):
        freq=sum(F((-1)**l*comb(j+1,l),2*(n-j+l)+1) for l in range(j+2))/4**(j+1)
        pref=angular*comb(2*n-j+1,j)*freq
        d=2*n+2-j
        for power,value in enumerate(binomial_coefficients(d)):
            if value:
                order=2*n+6-power
                out[order]=out.get(order,F(0))+pref*value
    return dict(sorted(out.items()))


def direct(n):
    ang=comb(2*n+4,n+2)/4**(n+2)
    def radial(r):
        q=exp(-r)
        g=-expm1(-r)/r
        def freq(t):
            m=(1-t*t)/4
            s=sqrt(1-q*(1-t*t))
            p=((s+t)/(2*g))**2
            h=(r*(1-t*t)/(2*(s+t)))**2
            return m*sum(p**j*h**(n-j) for j in range(n+1))
        return q*r**3/g**2*quad(freq,0,1,epsabs=1e-12,epsrel=1e-12)[0]
    return ang*quad(radial,0,100,epsabs=1e-12,epsrel=2e-12)[0]/factorial(2*n+5)


def leading_ratio(n):
    # Angular/fraction part of the single-reflection comparison, divided by its asymptotic.
    az=F(comb(2*n+4,n+2),4**(n+2))
    fra=sum(F(1,(2*n+3)*comb(2*n+2,2*i+1)) for i in range(n+1))
    return float(az*fra)*2*sqrt(pi)*n**2.5


if __name__=='__main__':
    assert coefficients(0)=={5:F(1,16)}
    assert coefficients(1)=={5:F(5,16*180),6:F(5,16*20),7:F(5*2,16*45)}
    for n in range(5):
        terms=coefficients(n)
        value=sum(float(v)*zeta_value(k,1) for k,v in terms.items())
        test=direct(n)
        assert abs(test-value) < 2e-12*value
        print('n',n,'b_n*C/(2n+5)!',f'{value:.13g}','direct',f'{test:.13g}',
              'zeta coefficients',json.dumps({k:str(v) for k,v in terms.items()}))
    for n in (16,64,256):
        print('n',n,'single-reflection/asymptotic',f'{leading_ratio(n):.9f}')
