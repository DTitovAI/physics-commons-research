"""Finite algebra and geometry checks. All tested constants are rational."""
from fractions import Fraction as Q
from itertools import product

def check():
    count = 0
    for r, K in product([Q(101,100), Q(5,4), Q(2), Q(7)], [Q(1), Q(2,5)]):
        x = (r-1)**2/(2*r)
        ell = x/K
        c = 2*K/(r-1)
        assert 1+2*x < r and c+2*K == r*c and 1+(c+2*K)*ell == r
        assert (r-1-x)**2 == x*x+2*x
        for k, k1, V, t, a, b in product([K,3*K],[K,2*K],[K,4*K],[ell,2*ell],
                                          [Q(1),Q(1,31),Q(1,10**9)],
                                          [Q(1),Q(1,29),Q(1,10**9)]):
            # a,b are cosines at departure and arrival.
            A,B,C,D = (a+t*k)/b,t/b,(k1*(a+t*k)+k*b)/b,(k1*t+b)/b
            assert A*D-B*C == a/b
            dr1, df1 = A+B*V,C+D*V
            p,w = a,k+V
            p1,w1 = b*dr1,k1*dr1+df1
            assert p1 == p+t*w and w1 == w+2*k1*p1/b
            ratio = (w1+c*p1)/(w+c*p)
            assert ratio >= r and b*ratio >= 2*K*ell/(1+c/(2*K))
            if t == ell and k1 == K and b == 1:
                assert ratio == r
            count += 1
    print("PASS exact derivative, displacement, expansion and grazing tests",count)
    # A normal orbit simultaneously attaining K and ell.
    a,b,d,h,z = Q(1,10**6),Q(1,1000),Q(1,100),Q(1,50),Q(1,10000)
    assert a/b**2 == 1
    assert d**2+h**2 > (2*(d-a)+b+z)**2
    assert (2*d*h)**2 > (2*b)**2*(d**2+h**2) and h>2*b
    assert Q(49,100)-b-Q(2,5)>Q(2,25) and Q(1,2)-h-b-Q(1,5)>Q(2,25)
    assert Q(1,2) > (Q(3,5)+Q(2,25))**2
    assert Q(4,5)**2>Q(1,2) and Q(3,5)>Q(1,2)
    print("PASS normal shuttle geometry and transverse blocking")
    # Compare accumulated length ratios with telescoping end factors.
    p,w=Q(1),Q(5)
    old = w
    K,ell,c = Q(1),Q(1,4),Q(2)
    base = w+c*p
    corrected = Q(1)
    for j in range(1,81):
        p1 = p+(ell+Q(j%3,10))*w
        w1 = w+2*(1+j%4)*p1*(j+1)
        corrected *= (w1/w)*((w1+c*p1)/w1)/((w+c*p)/w)
        p,w = p1,w1
    assert corrected == (w+c*p)/base == (w/old)*((w+c*p)/w)/(base/old)
    assert corrected >= 2**80
    print("PASS 80-step endpoint conversion")

if __name__ == "__main__":
    assert __debug__
    check()
