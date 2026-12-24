"""Test the bounded commutator words on a constant noncommuting connection."""
from math import sin, cos, sqrt, floor, log2
import json
e=(1.,0.,0.,0.)
def mul(q,r):
    a,b,c,d=q
    w,x,y,z=r
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y, a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)
def sub(q,r):
    return tuple(x-y for x,y in zip(q,r))
def norm(q):
    return sqrt(sum(x*x for x in q))
def sc(c,q):
    return tuple(c*x for x in q)
def star(q):
    a,b,c,d=q
    return (a,-b,-c,-d)
def prod(*w):
    z=e
    for q in w:
        z=mul(z,q)
    return z
def expq(q):
    s=norm(q)
    return (cos(s),)+sc(sin(s)/s,q)[1:] if s else e
def group(x,y):
    return prod(x,y,star(x),star(y))
def lie(x,y):
    return sub(mul(x,y),mul(y,x))
def power(x,n):
    if n<0:
        return power(star(x),-n)
    y=e
    while n:
        if n%2:
            y=mul(y,x)
            y=sc(1/norm(y),y)
        x=mul(x,x)
        x=sc(1/norm(x),x)
        n//=2
    return y
A=(0.,.8,.2,0.)
B=(0.,0.,.4,-.7)
results=[]
for k in range(4):
    exact=lie(A,B)
    for j in range(k):
        exact=lie(A,exact)
    assert norm(exact)>0.1
    for u in (-.42,.57):
        errs=[]
        for j in range(3,8):
            h=2.**(-j)
            x=expq(sc(h,A))
            y=expq(sc(h,B))
            c=group(x,y)
            for _ in range(k):
                c=group(x,c)
            actual=power(c,floor(u/h**(k+2)))
            errs.append(norm(sub(actual,expq(sc(u,exact)))))
        rate=log2(errs[0]/errs[-1])/4
        assert min(errs)>0 and .75<rate<1.25,(k,u,errs)
        results.append([k,u,round(rate,3)])
x,y,z=map(expq,(A,B,lie(A,B)))
assert abs(x[0]*y[0]-.5*(mul(x,y)[0]+mul(x,star(y))[0]))<1e-14
assert abs(prod(x,y,z)[0]-prod(y,x,z)[0])>.1
print(json.dumps(dict(powered_word_orders_times_rates=results,oriented_trace_separates=True)))
