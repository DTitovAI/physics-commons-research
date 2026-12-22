"""Independent rational enclosure for the four-spin chain in submission/."""
from fractions import Fraction as Q
from pathlib import Path
import json
assert __debug__
class I:
    def __init__(self,a,b=None):
        self.lo,self.hi=a,a if b is None else b
        assert self.lo<=self.hi
    def __add__(self,y):
        return I(self.lo+y.lo,self.hi+y.hi)
    def __sub__(self,y):
        return I(self.lo-y.hi,self.hi-y.lo)
    def __mul__(self,y):
        v=[a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return I(min(v),max(v))
    def __truediv__(self,y):
        assert y.lo>0
        return self*I(1/y.hi,1/y.lo)

one=I(Q(1))
def moments(j):
    # The polar coordinate z has normalized density proportional to exp(j*z)
    # on [-1,1] in dimension three. Integrate z^k termwise.
    term=Q(1)
    v=[Q(0)]*5
    for r in range(41):
        for k in range(5):
            if (r+k)%2==0:
                v[k]+=term/(r+k+1)
        term*=j/(r+1)
    tail=term/(1-j/42)
    mu=[I(a,a+tail)/I(v[0],v[0]+tail) for a in v]
    h=(one-mu[2])/I(Q(2))
    return mu[1],mu[2],mu[4],h

x=json.loads(Path('submission/witness.json').read_bytes())
assert x['n']==3 and x['sites']==4 and x['order']==14
assert x['f']==[dict(coefficient=[1,1],powers=[0,1,0,0,1,0])]
assert x['g']==[dict(coefficient=[1,1],powers=[0,0,1,1,0,0])]
js=[Q(*w) for w in x['couplings']]
assert js==[Q(1,4),0,0,Q(1,3),0,Q(1,5)]
a,u,_,h=moments(js[0])
_,v,v4,_=moments(js[3])
c,w,_,k=moments(js[5])
common=c*a*v
second=h*v+(u-h)*v4
joint=k*u*v+(w-k)*second
cov=joint-common*common
reduced=c*c*second-common*common
conditional=cov-reduced
assert conditional.lo>0 and reduced.lo>0
def dyadic(b):
    return Q(b['mantissa'])*Q(2)**b['exponent2']
d=json.loads(Path('check_output.txt').read_bytes())['covariance_interval']
assert dyadic(d['lower']) <= cov.lo <= cov.hi <= dyadic(d['upper'])
for name,z in [('total',cov),('after integrating leaf 3',reduced),('averaged conditional',conditional)]:
    print(name, 'enclosed in units of 10^-18:', z.lo*10**18//1, -((-z.hi)*10**18//1))
