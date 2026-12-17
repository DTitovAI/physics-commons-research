"""Exact radial balance and scale checks. Only the radial variable is sampled."""
from fractions import Fraction as F
from itertools import product
def main():
    for ell,h in product([4,10,21,100,999,13000],[F(1,10),F(1,3),F(1)]):
        S=ell+3*h
        b=(S**3-ell**3)/((ell+2*h)**3-(ell+h)**3)
        assert 1<b<4
        tot=F(0)
        for j,w in enumerate([-1,b-1,-1]):
            l=ell+j*h
            for i in range(11):
                r=l+h*F(i,10)
                integral=tot+w*(r**3-l**3)/3
                assert abs(integral/r**2)<=10*h
            tot=integral
        assert tot==0
        # A globally renormalized shrunken core has a field even deep inside.
        assert ((S/ell)**3-1)*ell/6 >= h/2
    # Exponents in N for the three terms in the order of (1).
    for power,rate in [(15,F(1,12)),(7,F(1,6))]:
        assert 1-rate==-F(1,3)+power*rate
        assert F(1,3)+rate<=1-rate
        print("gradient exponent",power,"gives power",1-rate)
    assert F(10,3)-F(7,3)/4==F(11,4)<3
    print("18 shells, all ray integrals zero; cutoff exponent 11/4 < 3")
if __name__=="__main__":main()
