"""Exact centered-moment algebra and direction of a free point pair."""
from fractions import Fraction as Q
from itertools import product


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def diff(x,y):
    return (x[0]-y[0],x[1]-y[1])


def kernel(x):
    s=dot(x,x)
    return (-x[1]/s,x[0]/s)


def moments(points):
    mu=tuple(sum(p)/Q(len(p)) for p in zip(*points))
    pts=[diff(p,mu) for p in points]
    total=Q(0)
    count=0
    for x,z in product(pts,repeat=2):
        v=diff(x,z)
        if not dot(v,v):
            continue
        a,b=dot(x,x),dot(z,z)
        cross=x[1]*z[0]-x[0]*z[1]
        sub=(a-b)*cross
        rem=(a*a-b*b)*cross/dot(v,v)-sub
        assert rem==2*(a-b)*dot(x,z)*cross/dot(v,v)
        assert abs(rem)<=4*a*b
        total+=sub
        count+=1
    assert total==0
    return count


cloud=list(product(range(-3,4),range(-2,3)))+[(11,3),(8,-7)]
print("Ordered unequal pairs with centered sixth-moment checks:",moments(cloud))
for k in range(2,202):
    h=Q(1,k)
    hi=(Q(1),h/2)
    lo=(Q(1),-h/2)
    assert kernel(diff(hi,lo))==(-1/h,0)
    assert kernel(diff(lo,hi))==(1/h,0)
    # Reversing the signs would point away from the center.
    assert -kernel(diff(hi,lo))[0]>0
print("Free velocity sign and equality at 200 rational separations: OK")
