"""All ordered entries at a unit time separation, using integer Wick sums."""
from itertools import product
from fractions import Fraction as F
import json
I=range(4)
eq=lambda a,b:int(a==b)
sign=lambda i:(-1 if i==3 else 1)
def fields(i,j,k,l):
    return sign(i)*sign(j)*(eq(i,k)*eq(j,l)-eq(i,l)*eq(j,k))
def stress(i,j):
    # A term has coefficient times 4, then two curvature index pairs.
    rows=[(4,(i,m),(j,m)) for m in I]
    if i==j:rows.extend([(-1,(a,b),(a,b)) for a,b in product(I,repeat=2)])
    return rows
def wick(i,j,k,l):
    return F(sum(a*b*(fields(*p,*s)*fields(*q,*t)+fields(*p,*t)*fields(*q,*s))
                 for a,p,q in stress(i,j) for b,s,t in stress(k,l)),16)
def d4(i,j,k,l):
    # Derivatives of |x|^-4 at e4.
    z=[i,j,k,l]
    both=eq(i,j)*eq(k,l)+eq(i,k)*eq(j,l)+eq(i,l)*eq(j,k)
    one=sum(eq(z[a],z[b])*all(z[c]==3 for c in I if c not in (a,b))
            for a in I for b in I if a<b)
    return 24*both-192*one+1920*int(z==[3]*4)
def pp(i,j,k,l):
    return (eq(i,j)*eq(k,l)*sum(d4(a,a,b,b) for a,b in product(I,repeat=2))
            -eq(i,j)*sum(d4(a,a,k,l) for a in I)
            -eq(k,l)*sum(d4(i,j,a,a) for a in I)+d4(i,j,k,l))
def spin(i,j,k,l):
    return F(pp(i,k,j,l)+pp(i,l,j,k),2)-F(pp(i,j,k,l),3)
for i,j,k,l in product(I,repeat=4):
    conf=sign(i)*sign(j)*F(eq(i,k)*eq(j,l)+eq(i,l)*eq(j,k),2)-F(eq(i,j)*eq(k,l),4)
    assert wick(i,j,k,l)==4*conf and spin(i,j,k,l)==320*conf
print(json.dumps(dict(entries=4**4,wick_xy=int(wick(0,1,0,1)),operator_xy=int(spin(0,1,0,1)),
                      wick_time=int(wick(3,3,3,3)),operator_time=int(spin(3,3,3,3)))))
