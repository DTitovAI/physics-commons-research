"""Rational checks for two finite illustrations, the qutrit input and compression."""
from fractions import Fraction as Q
from math import comb, factorial
if not __debug__:
    raise RuntimeError("enable assertions")

def expbounds(t,n=48):
    assert 0<=t<n+2
    terms=[t**i/factorial(i) for i in range(n+2)]
    # Keep exact arithmetic even for zero or integer t.
    assert isinstance(t,Q)
    lo=sum(terms[:-1])
    return lo,lo+terms[-1]/(1-t/(n+2))
def Jlower(u):
    x=u/(2+u)
    return (1+u)*2*sum(x**(2*j+1)/(2*j+1) for j in range(24))-u
def prove(d,L,u,goal):
    # Verify lower bound t on half the exponent, then use exp(t) >= its partial sum.
    exponent=(d*Jlower(u)/expbounds(L)[1]-L)/2
    t=Q(int(exponent*10**6),10**6)
    upper=1/expbounds(t)[0]
    assert 0<t<=exponent
    assert L>goal*(1+u+8*(L+2)*upper)
    print('d =',d,'L =',L,'u =',u,'proves d*v_d >',goal)
def planes(d):
    # Beta(3,d-3) density integrated in y=1-X.
    w=Q(11*d,18)
    q=1-1/w
    mass=3*comb(d-1,3)
    terms=[(-1)**j*comb(3,j)*q**(d-3+j)*(w-1)/((d-3+j)*(d-2+j)) for j in range(4)]
    return Q(d*mass,3*(d-1))*sum(terms)
def prior(d):
    return Q(59*d*d-72*d+16,4*(d*d-1)*3*d)*Q(3*d-4,3*d)**(d-1)
def qutrit():
    a=Q(3,8)
    u=(Q(2,4)+6*a)/4
    assert u==Q(11,16)
    right=[Q(1,2)+(a-u)/2,Q(1,2)+a+u,3*(u-a)/2]
    assert right==[Q(11,32),Q(25,16),Q(15,32)]
    x,y=Q(7,12),Q(5,4)
    assert 3*x+y==3
    assert [Q(5,4)*x-Q(1,12)-Q(3,8)+x/8,Q(5,4)*y,3*y/8]==right
    assert planes(4)==Q(10132057,31624560)>Q(112,405)==prior(4)
    assert planes(4)<Q(13,36)
    assert all(planes(d)>prior(d) for d in range(4,129))
    print('qutrit coefficients and rank-three cutoff OK, d=4 visibility',planes(4))
    print('rank-three bound exceeds the rank-two expression at d=4,...,128 individually')
if __name__=='__main__':
    qutrit()
    prove(1024,Q('3.3'),Q('1.05'),Q('1.55'))
    prove(10**6,Q('7.6'),Q('.33'),Q('5.65'))
    # Constants in (1) and the derivative bound of (6)
    assert expbounds(Q(2))[0]>4
    assert expbounds(Q(4))[0]>32
    assert 1<expbounds(Q(1))[1]<32
    print('elementary exponential comparisons passed')
