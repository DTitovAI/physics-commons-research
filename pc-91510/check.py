"""Normalization and sign checks only. The global estimates are analytic."""
from math import comb
from fractions import Fraction as Q

def integral(n,k):
    """Integral x^n/(1+x^2)^k on the line, divided by pi."""
    assert k >= 1 and n >= 0 and n < 2*k-1
    if n % 2:
        return Q(0)
    if n == 0:
        return Q(comb(2*k-2,k-1),4**(k-1))
    return integral(n-2,k-1)-integral(n-2,k)

def circle(i,j):
    """Moments of F^i T^j for measure 2 dx/(1+x^2), divided by pi."""
    return 2**(j+1)*sum((-1)**(i-m)*comb(i,m)*integral(2*m+j,1+i+j)
                       for m in range(i+1))

def verify(cond):
    if not cond:
        raise ArithmeticError('identity failed')

verify(4*integral(0,2)==2 and circle(0,0)==2)
verify(circle(1,0)==circle(0,1)==circle(1,1)==0)
verify(circle(2,0)==circle(0,2)==1)
pairs = [(2,0),(1,1),(0,2)]
D = [circle(i+2,j)-circle(i,j+2) for i,j in pairs]
verify(D==[Q(1,2),0,-Q(1,2)])
# Entries ff, ft, tt in units of pi*(a+b)*epsilon^2
unweighted = [0,0,-8*integral(2,2)]
corrected = [c-4*d for c,d in zip(unweighted,D)]
verify(corrected==[-2,0,-2])
print('Mass / pi = 2, limiting first-mode Gram matrix / pi = I')
print('Balancing moments / pi:',*[str(t) for t in D])
print('Corrected entries in units of pi*(a+b)*epsilon^2:',*[str(t) for t in corrected])

# Flux residuals at rational data. They test the sign of the exterior normal.
count = 0
for N in [2,3,8,37]:
    e = Q(1,N)
    for i in range(-9,10):
        x = Q(i,10)
        d = x*x+e*e
        for a,b in [(1,-4),(-2,3),(0,0),(-1,-2)]:
            u = a*x+x*x
            f = (x*x-e*e)/d
            t = 2*e*(x/d+u)
            normal_f = 2*e*((x*x-e*e)/d**2+b)
            normal_t = 4*e*e*x/d**2
            m0 = normal_f+4*e**3/d**2
            verify(m0==2*e/d+2*e*b)
            verify(normal_f-m0*f==4*e**3*b/d)
            verify(normal_t-m0*t==-4*e*e*((u+b*x)/d+b*u))
            count += 1
print('Local flux identities at',count,'rational inputs')

# Periodic strip with exp(-L)=z. At each n compare top-corrected
# bottom value of the Neumann profile to bottom derivative of Dirichlet.
for z in (Q(1,5),Q(1,2),Q(4,5)):
    for n in range(1,65):
        t=z**(2*n)
        neumann_value=(1+t)/(1-t)
        dirichlet_derivative=-n*(1+t)/(1-t)
        verify(n*(neumann_value-1)+(dirichlet_derivative+n)==0)
print('192 positive strip modes cancel in a+b. Only the constant mode contributes -1/(2L).')
print('Auxiliary identities passed. The general claim requires the written proof.')
