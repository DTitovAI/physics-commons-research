"""Check section 6 on the maximal torus by Laurent polynomials."""
from fractions import Fraction as Q

class L(dict):
    def __add__(self,y):
        z=L(self)
        for k,v in rep(y).items(): z[k]=z.get(k,0)+v
        return L((k,v) for k,v in z.items() if v)
    __radd__=__add__
    def __neg__(self):return L({k:-v for k,v in self.items()})
    def __sub__(self,y):return self+-rep(y)
    def __rsub__(self,y):return rep(y)+-self
    def __mul__(self,y):
        z=L()
        for (i,j),v in self.items():
            for (u,w),b in rep(y).items():
                z[i+u,j+w]=z.get((i+u,j+w),0)+v*b
        return L((k,v) for k,v in z.items() if v)
    __rmul__=__mul__
    def dd(self,i):return L({k:v*k[i] for k,v in self.items() if k[i]})
def rep(x):return x if isinstance(x,L) else L({(0,0):Q(x)}) if x else L()
def pair(x,y):
    # metric on (theta,phi,-theta-phi) is [[2,1],[1,2]]
    return -Q(1,3)*sum((2 if i==j else -1)*x.dd(i)*y.dd(j) for i in (0,1) for j in (0,1))
def check():
    if not __debug__:raise RuntimeError('enable assertions')
    roots=((1,0),(0,1),(-1,-1))
    c=L({k:Q(1) for k in roots})
    d=L({(-i,-j):Q(1) for i,j in roots})
    x=(c+d)*Q(1,6)
    yy=-(c-d)*(c-d)*Q(1,36)
    J=rep(1)
    for i,u in enumerate(roots):
        for v in roots[i+1:]:
            z=(u[0]-v[0],u[1]-v[1])
            J=J*(2-L({z:1,(-z[0],-z[1]):1}))
    def weighted_lap(f):
        return pair(J,f)-J*sum((2 if i==j else -1)*f.dd(i).dd(j)*Q(1,3) for i in (0,1) for j in (0,1))
    G=pair(x,x)
    assert J and G and weighted_lap(x)==J*x*Q(-8,3)
    assert G==Q(1,6)+x*Q(1,3)-x*x*Q(1,2)+yy*Q(1,6)
    assert weighted_lap(G)==J*(Q(-1,9)-x*Q(4,3)+x*x*Q(29,9)-yy*Q(11,9))
    assert weighted_lap(G)!=J*(Q(-1,9)-x*Q(4,3)+x*x*Q(29,9)-yy*Q(14,9))
    print("Radial Laplacian and gradient identities passed coefficientwise.")
if __name__=='__main__':check()
