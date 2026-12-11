"""Exact integer interval proof for all C3-invariant 9-point configurations."""
from functools import lru_cache
from math import isqrt


S = 1 << 40
SLAB = ((-99*S//128,-77*S//128),(-15*S//128,15*S//128),(77*S//128,99*S//128))


def ceiling(n, d):
    return -((-n)//d)


@lru_cache(maxsize=None)
def radii(pair):
    l,h = pair
    small = max(l,-h,0)
    large = max(abs(l),abs(h))
    return isqrt(S*S-large*large),isqrt(S*S-small*small)+1


def energy_lower(box):
    radii_intervals = list(map(radii,box))
    result = 0
    for _,upper in radii_intervals:
        result += isqrt(3*S*S)*S//upper
    for i,j in ((0,1),(1,2),(0,2)):
        a,b = box[i],box[j]
        product = min(x*y for x in a for y in b)
        r,t = radii_intervals[i],radii_intervals[j]
        near = 2*S*S - 2*product - r[0]*t[0]
        far = 2*S*S - 2*product + 2*r[1]*t[1]
        if min(near,far)<=0:
            return 26*S
        result += 6*isqrt(S**4//near) + 3*isqrt(S**4//far)
    return result


def split(box):
    i = max(range(len(box)),key=lambda i:box[i][1]-box[i][0])
    l,h = box[i]
    mid = (l+h)//2
    assert l<mid<h
    return [box[:i]+(pair,)+box[i+1:] for pair in ((l,mid),(mid,h))]


def isolate():
    todo = [((-S,S),)*3]
    counted = [0,0,0]
    while todo:
        b = todo.pop()
        if b[0][0]>b[1][1] or b[1][0]>b[2][1] or b[0][0]>b[2][1]:
            counted[0] += 1
        elif all(l>=s and h<=t for (l,h),(s,t) in zip(b,SLAB)):
            counted[1] += 1
        elif energy_lower(b)*10**6 > 25759987*S:
            counted[2] += 1
        else:
            todo.extend(split(b))
    return counted


class I:
    """[l/S,h/S] with outward rounding of every operation."""
    __slots__ = ('l','h')

    def __init__(self,l,h):
        self.l,self.h = l,h

    def __add__(self,other):
        o = num(other)
        return I(self.l+o.l,self.h+o.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h,-self.l)

    def __sub__(self,o):
        return self+(-num(o))

    def __rsub__(self,o):
        return num(o)+(-self)

    def __mul__(self,other):
        o = num(other)
        terms = (self.l*o.l,self.l*o.h,self.h*o.l,self.h*o.h)
        return I(min(terms)//S,ceiling(max(terms),S))

    __rmul__ = __mul__

    def __truediv__(self,other):
        o = num(other)
        assert o.l*o.h>0
        return self*I(S*S//o.h,ceiling(S*S,o.l))

    def __rtruediv__(self,o):
        return num(o)/self


def num(x):
    return x if isinstance(x,I) else I(x*S,x*S)


def square(x):
    return I(max(x.l,-x.h,0)**2//S,ceiling(max(abs(x.l),abs(x.h))**2,S))


def sqrt(x):
    x = num(x)
    assert x.l>=0
    return I(isqrt(x.l*S),isqrt(x.h*S)+1)


def twist_and_convexity(box):
    z = [I(l,h) for l,h in box]
    r = [sqrt(1-square(v)) for v in z]
    half = I(S//2,S//2)
    H = [[num(0) for _ in z] for _ in z]
    slopes = []
    for i in range(3):
        r2 = square(r[i])
        H[i][i] = sqrt(3)*(1+2*square(z[i]))/(square(r2)*r[i])
    for i,j,adjacent in ((0,1,True),(1,2,True),(0,2,False)):
        rr = r[i]*r[j]
        angular = num(0)
        terms = ((half,2),(num(-1),1)) if adjacent else ((num(1),1),(-half,2))
        for c,repeat in terms:
            t = z[i]*z[j]+c*rr
            d2 = 2-2*t
            if d2.l<=0:
                return False
            f1 = 1/(d2*sqrt(d2))
            f2 = 3*f1/d2
            angular += repeat*(f2*square(rr)*(1-square(c))-f1*rr*c)/3
            ti = z[j]-c*z[i]*r[j]/r[i]
            tj = z[i]-c*z[j]*r[i]/r[j]
            H[i][i] += 3*repeat*(f2*square(ti)-f1*c*r[j]/(square(r[i])*r[i]))
            H[j][j] += 3*repeat*(f2*square(tj)-f1*c*r[i]/(square(r[j])*r[j]))
            H[i][j] += 3*repeat*(f2*ti*tj+f1*(1+c*z[i]*z[j]/rr))
        slopes.append(angular if adjacent else -angular)
    a,b,c = slopes[0].l,slopes[1].l,slopes[2].h
    if min(a,b)<=0 or c*(a+b)>=a*b:
        return False
    # Certify the Hessian minus the identity by its three leading principal minors.
    x,y,z = [H[i][i]-1 for i in range(3)]
    u,v,w = H[0][1],H[0][2],H[1][2]
    return (x.l>0 and (x*y-square(u)).l>0 and
            (x*y*z+2*u*v*w-x*square(w)-y*square(v)-z*square(u)).l>0)


def slab_check():
    todo = [SLAB]
    leaves = 0
    while todo:
        box = todo.pop()
        if twist_and_convexity(box):
            leaves += 1
        else:
            todo.extend(split(box))
    return leaves


if __name__ == '__main__':
    excluded,covered,energy = isolate()
    print(f'Height search: {excluded} ordering exclusions, {energy} energy exclusions, '
          f'{covered} boxes inside the stated slab.',flush=True)
    print(f'Twist locking and Hessian > I certified on all {slab_check()} leaves of the slab.')
