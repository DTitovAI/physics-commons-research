"""Optional cross-check. Supply the authorized reference module externally."""
import random
import reference as oracle
import checkrank as m
class F:
    def __init__(self,a,b=0):
        self.x,self.y=a%p,b%p
    def __mod__(self,k):
        assert k==p
        return self
    def __add__(self,z):
        if type(z)==int:z=F(z)
        return F(self.x+z.x,self.y+z.y)
    __radd__=__add__
    def __neg__(self):
        return F(-self.x,-self.y)
    def __sub__(self,z):
        return self+(-z)
    def __mul__(self,z):
        if type(z)==int:z=F(z)
        return F(self.x*z.x-self.y*z.y,self.x*z.y+self.y*z.x)
    __rmul__=__mul__
    def __pow__(self,k,mod=None):
        if k==-1:
            return F(self.x,-self.y)*pow(self.x**2+self.y**2,-1,p)
        assert k==4
        return (self*self)*(self*self)
    def __repr__(self):
        return str((self.x,self.y))
def spin(z):
    return [tuple(F(*v) for v in a) for a in z]
if not __debug__:raise SystemExit("enable assertions")
rng=random.Random(371435)
for i in range(4):
    p=m.P=oracle.random_prime(rng)
    pt=oracle.sample_point(6,p,rng)
    target=oracle.reference_value(pt)
    v,w=m.amplitudes(spin(pt['lam']),spin(pt['lamt']))
    data=m.bilinears(v,w)
    assert all((h.x,h.y)==(target,0) for h in [m.six(data,j) for j in m.legs])
    print("all six contractions agree at",p)
