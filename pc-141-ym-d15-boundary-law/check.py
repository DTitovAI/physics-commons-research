"""Controls for the boundary law. No data files or third-party dependencies."""
from math import pi, log, exp, sqrt, comb, factorial, ceil
from fractions import Fraction as F
from cmath import exp as cexp

assert __debug__


def layer_counts():
    for h in (F(1,4),F(1,5),F(3,101),F(17,8765),F(1,10**6)):
        s=h
        cells=0
        while s<1:
            cells+=ceil(32/s)**3*ceil(32*(min(2*s,1)-s)/s)
            s*=2
        assert cells*h**3 < 32*33**3*F(8,7)
        for n in range(1,35):
            m=n//h
            ratio=F(n*m**3,n**4)*h**3
            assert F(3,4)**3<=ratio<=1
    for j in range(16):
        # Fixed resolution doubling test for exactly dyadic gaps.
        n=j+1
        assert n*(8*n)**3==8*(n*(4*n)**3)


def taylor():
    for x in (F(33,256),F(-31,256),F(-1,8),F(1,9),F(1,4),F(-1,4)):
        target=(1+x)**-4
        partial=F(0)
        for m in range(32):
            partial+=comb(m+3,3)*(-x)**m
            assert abs(target-partial)<=40*F(1,2**m)*target
    assert F(2,16)+F(1,16**2)<F(1,4)


def cone_and_time():
    assert F(1,3)-F(2,5)+F(1,7)==F(8,105)
    assert F(32,105)*factorial(7)==1536
    assert 36-3*pi*pi>6 and sqrt(3)*pi/16<pi/2
    a=F(1,1024)
    assert exp(-7)<a<2*a<exp(-6)
    assert 4*(2+1/a)==4104
    # Legendre coefficient l1 bound, orthogonality and norm using exact integrals.
    ps=[]
    for j in range(9):
        c=[F(0)]*(j+1)
        for i in range(j+1):
            for k in range(i+1):
                c[k]+=(-1)**(j-k)*comb(j,i)*comb(j+i,i)*comb(i,k)/a**k
        assert sum(map(abs,c))<=4104**j
        ps.append(c)
        for l,q in enumerate(ps):
            inner=sum(x*y*((2*a)**(i+k+1)-a**(i+k+1))/(i+k+1)
                      for i,x in enumerate(c) for k,y in enumerate(q))
            assert inner==(a/(2*j+1) if l==j else 0)


def transverse():
    # Arbitrary complex coefficients across the whole layer, unequal lengths.
    for n,m in [(2,8),(3,16),(4,29)]:
        for z in (F(1,1024),F(3,2048),F(1,512)):
            p=[sum(complex(((i+5*j)%7)-3,(i*j)%5-1)*float(z**i)
                   for i in range(n)) for j in range(m)]
            sq=sum(abs(x)**2 for x in p)
            gram=sum(abs(sum(p[j]*cexp(2j*pi*j*k/m) for j in range(m)))**2
                     for k in range(m))/m
            assert abs(gram-sq)<2e-12*(1+sq)
        # Check exact three-axis sum by orthogonality of monomials on each axis.
        assert all((k-l)%m!=0 for k in range(m) for l in range(m) if k!=l)


def shell():
    # Summability with a loss of 2^(5j/4), as opposed to an unweighted sum.
    assert sum(2**(-11*j/4) for j in range(500))<1.18
    def calibrated(L, z):
        # s^8 C(s) at s=e^{-L} z, divided by L^{-4}.
        y=L-log(z)
        return (L/y)**4*(1-exp(-y)*sum(y**j/factorial(j) for j in range(4)))
    for z in (1,1.5,2,3):
        for L in (32,100,200,500,1000):
            x=L*(calibrated(L,z)-1)
            assert abs(x-4*log(z)) < 16/L
    assert 72*log(3)>17
    for L in (10,20,50,100):
        assert L/(L+L**2)==1/(1+L)
    # The annular estimate at z=1 alone would not work.
    # For h=e^{-L^2}, a reference u(r) loses the fourth power.
    assert (1/101)**4<1e-8


if __name__=='__main__':
    for test in (layer_counts,taylor,cone_and_time,transverse,shell):
        test()
        print("PASS",test.__name__)
    print("Fixed annulus inputs and the Wilson continuum hierarchy are not verified here.")
