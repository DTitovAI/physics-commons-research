"""PC-12291. Rigorous winding counts with integer complex disks. No imports beyond math."""
from math import isqrt

S = 1 << 80
ONE = (S, 0, 0)


def normup(a, b):
    return isqrt(a*a+b*b)+1


def mul(z, w):
    a,b,c = z
    x,y,t = w
    return ((a*x-b*y)//S, (a*y+b*x)//S,
            (normup(a,b)*t+normup(x,y)*c+c*t)//S+3)


def invert(z):
    a,b,c = z
    h = a*a+b*b-c*c
    if h <= 0:
        raise ZeroDivisionError
    return (a*S*S//h, -b*S*S//h, c*S*S//h+3)


def power(z, r):
    if r == 1:
        return z
    t = power(mul(z,z), r//2)
    return mul(z,t) if r % 2 else t


def cover(sign, p, d, r, height):
    # t in [(p-1)/d,(p+1)/d]. A contains lambda/r, not lambda.
    h = (d*d+p*p)*r
    A = sign*(d*d-p*p)*S//h, sign*2*p*d*S//h, (2*S)//(d*r)+3
    y = (0,0,0)
    result = []
    for n in range(1,height+1):
        u,v,z = mul(A,y)
        disk = (S-u,-v,z)
        if (S-u)**2+v*v <= z*z:
            raise ZeroDivisionError
        result.append(disk)
        if n < height:
            u,v,z = mul(A,(y[0]-S,y[1],y[2]))
            y = power(invert((S-u,-v,z)), r)
    return result


def arcs(r, height):
    for sign in (1,-1):
        stack = [(0,1)]
        while stack:
            p,d = stack.pop()
            try:
                yield d,cover(sign,p,d,r,height)
            except ZeroDivisionError:
                assert d < 2**48
                stack.extend(((2*p+1,2*d),(2*p-1,2*d)))


def crossing(a,b,x,y):
    cross = a*y-b*x
    return int(b <= 0 < y and cross > 0)-int(y <= 0 < b and cross < 0)


def count(r, height):
    wind = [0]*height
    first = None
    pieces = depth = 0
    def add(left, right):
        for i,((a,b,c),(x,y,t)) in enumerate(zip(left,right)):
            assert (a-x)**2+(b-y)**2 <= (c+t)**2
            wind[i] += crossing(a,b,x,y)
    for d,cur in arcs(r,height):
        depth = max(depth,d.bit_length()-1)
        pieces += 1
        if first is None:
            first = cur
        else:
            add(prev,cur)
        prev = cur
    add(prev,first)
    print("r", r, "heights 1..",height, "arcs",pieces, "max depth",depth,
          "winding range",min(wind),max(wind),flush=True)
    assert all(w == 0 for w in wind)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    square = [(1,0),(0,1),(-1,0),(0,-1)]
    assert sum(crossing(*square[i-1],*p) for i,p in enumerate(square)) == 1
    count(2,84)
    for r in range(3,20):
        count(r,(52+r-3)//(r-2))
