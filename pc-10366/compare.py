"""Pointwise comparison for the ORIGINAL certificate. Decimal inputs as printed."""
from fractions import Fraction as F
from bounds import weights, shells, Bcurve, lattice

def compare():
    w=weights()
    layers=shells()
    for s,old_lower,old_lattice,p,q in [
        (F(3,2),'2.467826413597','2.460300808439',305511,305881),
        (F(2),'4.549414703841','4.537184719086',268310,269550)]:
        delta=abs(s/2-F(3,4))
        h=1/s+1/(3-s)
        u=lattice(delta,layers)
        l=Bcurve(delta,w)[0]
        assert h>u
        ratio=(u-l-F(34,10**8))/(h-u)
        printed=F(old_lower)/F(old_lattice)-1
        assert p<10**8*ratio<p+1<q<10**8*printed<q+1
        print('s',s,'original relative bound',ratio,'Eriksson printed ratio',printed)

if __name__=='__main__':
    assert __debug__
    compare()
