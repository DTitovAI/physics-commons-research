"""Direct obstruction. Rational enclosure of a compact two-variable domain."""
from fractions import Fraction as F
from collections import Counter
if not __debug__: raise RuntimeError('Run without -O')

def check(a,b,c,d,depth,stats):
    # a <= t <= b; c <= B <= d.  Here C=t^2 and p7=1.
    lo=max(c,a*a,1-2*b)
    hi=min(d,(1-a/2)**2)
    if lo>hi:
        stats['outside']+=1
        return
    # Enclose Q^2 and q from above. The product L(1+t^2-L)
    # increases in L on 0 <= L <= (1+t^2)/2.
    l=(1+lo+4*a*a)/6
    s=max(0,(hi+2*b-1)/2)
    p=l*(1+a*a-l)
    den=2*(2*lo+2*a+4*a*a)
    q=3*(hi+2*b-a*a)/den if den else F(2)  # force a subdivision
    if 0<l<=(1+a*a)/2 and 0<=q<1 and s*s*16<9*p:
        u=s*s/p
        if (u<(1-q*q)**2 and q+u<1 and u<(1-u)**2
                and q+2*s*s/(p+l*s)<1):
            stats['checked']+=1
            stats['depth']=max(stats['depth'],depth)
            return
    assert depth<12,(a,b,c,d)
    x,y=(a+b)/2,(c+d)/2
    for left,right in [(a,x),(x,b)]:
        for bottom,top in [(c,y),(y,d)]:
            check(left,right,bottom,top,depth+1,stats)
if __name__=='__main__':
    count=Counter()
    check(F(0),F(2,3),F(0),F(1),0,count)
    print('Rational rectangles',dict(count))
