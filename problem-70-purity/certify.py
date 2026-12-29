"""Rational certificate of the scalar estimates in proof.md. No sampling."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__:
    raise RuntimeError("enable assertions")
D=Q(1,50)
grid=10**10
def lo(x):
    assert x>=0
    v=Q(isqrt(int(x*grid**2)),grid)
    assert v*v<=x<(v+Q(1,grid))**2
    return v
def hi(x):
    return lo(x)+Q(1,grid)
def adequate(L,P):
    if not Q(65,100)<=L<=1: return False
    f=L**2-P**2/L**2
    if f<Q(48,100)**2: return False
    return lo(f)-hi((1-L**2)/2)>=Q(38,1000)
def tile(l,r):
    # U bounds a+b. z bounds a^2+b^2 from below.
    M=D/l
    z=min(l*(1-l),r*(1-r))-D/2
    if 2*r+M<=1:
        U=hi(r*(1-l-M))+M/2
    elif l>=Q(1,2):
        U=hi(l*(1-l))
    else:
        U=Q(1,2)
    J=(U**2-z)/2
    if not 0<=2*J<z: return False
    w=(z+lo(z*z-4*J*J))/(2*r)
    X=hi(w/l)
    if not (M*X<=w and 1-l<=2*w and w<=1-l):return False
    num=D+max(0,M*(2*X*(1-l-w)-l)+M*M*max(0,X*(X-2)))
    gap=num/(2*w-M*X)
    c=1-r-M-gap
    L=(l+c+lo((l-c)**2+4*l*w))/2
    return adequate(L,r+D/(2*l))
def cover(l,r,depth=0):
    if tile(l,r): return [(l,r)]
    assert depth<18,(l,r)
    q=(l+r)/2
    return cover(l,q,depth+1)+cover(q,r,depth+1)
def main():
    l=Q(11,100)
    r=Q(4,5)
    P=l+D/(2*l)
    s=1-3*D/2-2*P*(l+D)
    assert s>0 and adequate(s/(1-D)-2*(l+D)/s,P)
    rows=cover(l,r)
    assert rows[0][0]==l and rows[-1][1]==r
    assert all(a[1]==b[0] for a,b in zip(rows,rows[1:]))
    print("Cubic bound OK. Middle interval covered by",len(rows),"closed rational intervals.")
    B=Q(48,100)
    fac=Q(708,1000)
    assert 2*fac**2>1
    y=D/Q(38,1000)
    for t in [Q(19,100),Q(6,100),Q(46,1000)]:
        assert (B-fac*y)*t>D
        y=t
    assert Q(23,10)*(B-fac*y)>1
    assert Q(23,10)**2+((1+Q(23,10)**2*D)/Q(165,100))**2<Q(5,2)**2
    print("Exterior-square bootstrap OK.")
    m=1/r
    g=Q(3,4)/r
    c=g+1/(4*r)+D/(16*r**3)
    assert c<Q(126,100)
    assert m<=2*g and m*m+4*m*(g-m/2)+c*c<Q(218,100)**2
    rot=Q(222,1000)
    assert rot**2>2*(Q(2,5)/4/r**2)**2
    loss=1/(2*r)+D/(16*r**3)
    assert loss<Q(63,100)
    assert (Q(218,100)+rot)**2+Q(1,4)<Q(5,2)**2*(1-loss*D)
    assert Q(5,2)**2*4==25<49
    assert Q(4,5)*Q(7,10)+Q(3,5)*hi(Q(50,49)-Q(49,100))<1
    print("Rotation, normalization and final comparisons OK.")
if __name__=='__main__': main()
