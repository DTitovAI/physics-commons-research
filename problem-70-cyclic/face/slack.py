"""Exact positivity on the closed parameter box using Bernstein coefficients."""
from itertools import product
from math import comb, factorial

from sympy.polys.rings import ring
from sympy.polys.domains import ZZ


R, S1, S2, U, B = ring("s1,s2,u,b",ZZ)


class Quadratic:
    """Polynomial pair x+y*w in the real embedding w=(1+sqrt(17))/2."""
    def __init__(self, x=0, y=0):
        if isinstance(x,Quadratic):
            self.x,self.y = x.x,x.y
        else:
            self.x,self.y = R(x),R(y)

    def __add__(self, other):
        o = Quadratic(other)
        return Quadratic(self.x+o.x,self.y+o.y)

    def __neg__(self):
        return Quadratic(-self.x,-self.y)

    def __sub__(self,other):
        return self + (-Quadratic(other))

    def __rsub__(self,other):
        return Quadratic(other)-self

    def __mul__(self,other):
        o = Quadratic(other)
        q = self.y*o.y
        return Quadratic(self.x*o.x+4*q,self.x*o.y+self.y*o.x+q)

    __radd__ = __add__
    __rmul__ = __mul__

    def coefficients(self):
        return {e:(int(self.x.get(e,0)),int(self.y.get(e,0)))
                for e in self.x.keys()|self.y.keys()}


def numerators(largest,m,n):
    w = Quadratic(0,1)
    h1,h2,u,b = map(Quadratic,(S1,S2,U,B))
    z1,z2 = u*b,u*(1-b)
    a1,a2 = 8+2*w*(1+h1),8+2*w*(1+h2)
    b1,b2 = 8+2*w*(1-h1),8+2*w*(1-h2)
    b3 = 8+4*w
    e1,e2 = 1-h1*h1,1-h2*h2
    v1,v2 = e1*(1-z1),e2*(1-z2)
    cap = (1-u)*b1*b2+b3*(z1*b2+z2*b1)
    den = b3*b1*b2
    a = a1*a2
    x = e1*z1*a2+e2*z2*a1
    h = 16-w*w
    g = h*den*a-4*h*w*w*cap*x-8*w*w*cap*a*(v1+v2)
    k = 4*w*w*w*cap*a
    # Impose cost at most 1 - (m/n)r^2 for r=max(|s1|,|s2|,u).
    r=(h1,h2,u)[largest]
    g=n*g-m*r*r*h*den*a
    return g.coefficients(),(g*g-n*n*k*k*v1*v2).coefficients()


def positive(v):
    x,y = v
    # 2*(x+y*w)=(2*x+y)+y*sqrt(17).
    z=2*x+y
    if y==0:
        return z>0
    if y>0:
        return z>=0 or 17*y*y>z*z
    return z>0 and z*z>17*y*y


def blowup(poly,signs,largest,order):
    out = {}
    for (i,j,k,l),(x,y) in poly.items():
        assert i+j+k>=order
        rest = [i,j,k]
        rest.pop(largest)
        ix = (i+j+k-order,*rest,l)
        assert ix not in out
        sign = signs[0]**i * signs[1]**j
        out[ix]=x*sign,y*sign
    return out


def fibers(degrees,axis):
    ranges = [range(n+1) if i!=axis else range(1) for i,n in enumerate(degrees)]
    for base in product(*ranges):
        yield [base[:axis]+(i,)+base[axis+1:] for i in range(degrees[axis]+1)]


def bernstein(poly,degrees):
    array = poly.copy()
    for axis,n in enumerate(degrees):
        weights = [[comb(k,i)*(factorial(n)//comb(n,i)) for i in range(k+1)]
                   for k in range(n+1)]
        for ix in fibers(degrees,axis):
            vals = [array.get(e,(0,0)) for e in ix]
            for k,e in enumerate(ix):
                ww = weights[k]
                array[e]=(sum(ww[i]*vals[i][0] for i in range(k+1)),
                          sum(ww[i]*vals[i][1] for i in range(k+1)))
    return array


def check(m=1,n=40):
    counts = dict(G=0,F=0)
    for largest in range(3):
        g,f=numerators(largest,m,n)
        for name,poly,order in (("G",g,0),("F",f,2)):
            for signs in product((-1,1),repeat=2):
                patch = blowup(poly,signs,largest,order)
                degree = tuple(map(max,zip(*patch)))
                coeff = bernstein(patch,degree)
                for key,value in coeff.items():
                    if not positive(value): raise AssertionError((name,largest,signs,key,degree))
                counts[name] += len(coeff)
    print("Bernstein slack",m,n,"positive coefficients on twelve charts",counts)
if __name__=="__main__":
    import sys
    check(*map(int,sys.argv[1:]))
