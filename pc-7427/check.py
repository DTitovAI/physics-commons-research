"""Rational certificate for the two operating points in Section 7. Standard library."""
from fractions import Fraction as F
from math import factorial, isqrt

def up(x, d=10**15):
    x = F(x)
    return F(isqrt((x.numerator*d*d)//x.denominator)+1,d)

def exp_upper(x,n=18):
    assert 0 <= x < n+2
    return sum(x**j/factorial(j) for j in range(n+1)) + x**(n+1)/factorial(n+1)/(1-x/(n+2))

def test(q,p,v,target):
    alpha=F(1,20)
    beta=up(1+alpha**2)*(1-q*q)/2
    H=p*p+p*q*q/3+v/6+v*p+v*v/3
    t=12
    # Integral in distance of the convolution bound. The factorial controls the tail.
    S=sum(beta**j/(factorial(j)*(2*j+1)*(j+1)) for j in range(t+1))
    S+=beta**(t+1)/(factorial(t+1)*(2*t+3)*(t+2)*(1-beta/(t+2)))
    nonlinear=up(2*(p+v/2)*H*(1+q)/(1-q))*S
    # pi < 22/7
    noise=up(F(22,7)/4*2*v*(1+2*q)/3)
    z=noise+nonlinear
    ratio=2*p/(z*z*exp_upper(1+2*alpha*q*q/3))
    r=target/q
    assert ratio>1 and ratio**r.denominator>2**r.numerator
    print("q =",q,"p =",p,"v = sigma^2 =",v)
    print("E|error| upper (rounded up to 1e-9):", (z*10**9).__ceil__(),"/ 1000000000")
    print("entropy ratio lower (rounded down to 1e-6):",(ratio*10**6).__floor__(),"/ 1000000")
    print("strict bit target:",target,"PASS")

if __name__=="__main__":
    assert __debug__
    test(F(11,20),F(27,1000),F(1,1000),F(13,10))
    test(F(7,10),F(8,1000),F(1,10000),F(12,5))
    assert 1+(1+F(1,1000))/F(1,1000)==1002<2**10
    assert 1+(1+F(1,10000))/F(1,10000)==10002<2**14
    print("energy upper bounds PASS")


def carrier(L,goal):
    from math import comb
    sinc8=F(sum((-1)**k*comb(8,k)*(4-k)**7 for k in range(5)),factorial(7))
    assert sinc8==F(151,315)
    fourth=F(9,4)*(2*(F(2,3)**2+2*F(1,6)**2)-sinc8)
    assert fourth==F(41,35)
    v=F(1,1000)
    a=F(1,20)
    grad=F(2,5)/L**2
    energy=exp_upper(2*a)*(grad+(fourth-1)/2+4*v/3+v*v)
    overlap=1-up(energy)*(up((1+a*a)*grad)+up(3*(1+v)))
    assert overlap>0
    # log(2) < 7/10 by the first four terms of exp(7/10).
    assert sum(F(7,10)**j/factorial(j) for j in range(4))>2
    bits=overlap**2/(F(3,2)*L*(1+2*v)*F(7,10))
    assert bits>goal
    print("unit-power letter spacing",L,"overlap >", F((overlap*1000).__floor__(),1000),
          "bit rate >",goal,"PASS")

if __name__=="__main__":
    carrier(F(5,2),F(13,1000))
    carrier(F(4),F(26,1000))

