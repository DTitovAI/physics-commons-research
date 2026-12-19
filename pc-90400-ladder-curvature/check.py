"""Replay with standard Python assertions enabled. No external files or network."""
from math import comb
from fractions import Fraction
import bounds as b
import finite
from flint import arb as R,arb_series as S,ctx

def zero(v):
    assert v.contains(0) and abs(v)<R('1e-55'),v
def controls():
    r=b.r
    Z=S([0,r])
    D=(1-Z)*Z.exp()
    T=2*(Z/2).exp()/(1+D)
    Y=T*b.J
    TY=T*Y
    E=S([TY[i]/(2*i+3) for i in range(40)])
    YY=Y*Y
    CZ=S([YY[i]/(2*i+2) for i in range(40)])
    A=(-Z/2).exp()-(1-Z)*(Z/2).exp()
    JA=b.J*A
    rem=S([JA[i+2]/(2*(i+1)*r**2) for i in range(40)])
    rem=rem-2*b.J*b.G-4*S(b.F)*b.G**2
    H=4*S(b.F)
    amp=S(b.a)
    for i in range(36):
        zero(((H*E)**2-amp)[i])
        zero((CZ-amp/H-rem)[i])
        zero((H*(1-D)-Z**2*(1+D))[i])
    assert not rem[0].contains(0)
    print('Three analytic identities checked through degree 35, zero-hole correction nonzero.')
    for n in range(1,9):
        dist=finite.exact((1<<(2*n))-1,n)
        for h in range((n-1)//2+1):
            t=n-2*h-1
            val=CZ[t] if h==0 else (E**2/H**(h-1))[t]
            p=dist[n-h]
            zero(2*val/r**t-R(p.numerator)/p.denominator)
    print('Direct priority recursion agrees with run formula for every layer through length 8.')
    for t,h in [(0,4),(5,0),(4,1),(2,17),(10,12)]:
        N=t+h
        u=R(h)/N
        F=S(b.F)
        V=(1-u)*F+u*S([0,1])*F.derivative()
        y=S([0,1])
        # f=y V vanishes at x and gives Df=y F.
        zero(((y*V-y*F/N)/F**(h+1))[t])
    print('Residue identity checked at both endpoints and interior examples.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    controls()
    b.sums()
    finite.check_finite()
