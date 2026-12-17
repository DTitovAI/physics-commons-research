"""Signed versus absolute crossing cost, and sparse boundary growth."""
from math import log,cosh,sinh,sqrt
from fractions import Fraction as Q
from itertools import product

def cancellation():
    # log Z_+ - log Z_- for two deleted-state magnetizations.
    def phi(m,t): return log(cosh(t)+m*sinh(t))
    for t in (0.1,0.01,0.001):
        def cost(h): return phi(.75,h)-phi(-.25,h)
        signed=abs((cost(t)+cost(-t))/2)
        absolute=(abs(cost(t))+abs(cost(-t)))/2
        assert signed<=t*t and absolute>t*t
        print('amplitude',t,'signed/bound %.5f'%(signed/(t*t)),
              'absolute/bound %.3f'%(absolute/(t*t)))
    # Taylor bound around the mean, including different deletion laws.
    for a,b,m,p in product((-3.,-.1,.2,2.),(-1.3,.5,2.1),(-1.,-.3,.5,1.),(.25,.5,.75)):
        avg=p*a+(1-p)*b
        var=p*(1-p)*(a-b)**2
        assert abs(p*phi(m,a)+(1-p)*phi(m,b))<=abs(avg)+var/2+1e-12

def sparse():
    # X at distance 2^j. Evaluate partial sums at L=2^k, never truncate in proof.
    for k in (4,8,16,32,64):
        L=2**k
        a=sum(min(L,2**j)*2.**(-j/2) for j in range(1,301))/sqrt(L)
        b=sum(min(L,2**j)*2.**(-j/3) for j in range(1,301))/sqrt(L)
        assert a<6 and b>=L**(1/6)
        print('dyadic k',k,'normalized costs (no common factor 2) %.5f %.5f'%(a,b))

if __name__=='__main__':
    cancellation()
    sparse()
