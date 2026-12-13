"""Exact polynomial checks from the flux potential, using no symbolic packages."""
from fractions import Fraction as Q
from itertools import product
assert __debug__

class P(dict):
    # formal variables v,y,z
    def __init__(self,d):
        super().__init__((k,Q(v)) for k,v in d.items() if v)
    def __neg__(self):
        return P({k:-a for k,a in self.items()})
    def __add__(self,q):
        q=poly(q)
        return P({k:self.get(k,0)+q.get(k,0) for k in self.keys()|q.keys()})
    __radd__=__add__
    def __sub__(self,q):return self+(-q)
    def __rsub__(self,q):return (-self)+q
    def __mul__(self,q):
        out={}
        for a,x in self.items():
            for b,y in poly(q).items():
                key=tuple(i+j for i,j in zip(a,b))
                out[key]=out.get(key,0)+x*y
        return P(out)
    __rmul__=__mul__
    def __truediv__(self,q):return self*Q(1,q)
    def __pow__(self,n):
        ans=one
        for i in range(n):ans=ans*self
        return ans
    def der(self,i):
        out={}
        for a,x in self.items():
            if a[i]:
                k=list(a)
                k[i]-=1
                out[tuple(k)]=a[i]*x
        return P(out)
    def at(self,*point):
        p=[poly(q) for q in point]
        tables=[[one] for q in p]
        val=zero
        for k,c in self.items():
            term=poly(c)
            for j,m in enumerate(k):
                while m>=len(tables[j]):
                    tables[j].append(tables[j][-1]*p[j])
                term=term*tables[j][m]
            val=val+term
        return val

one=P({(0,0,0):1})
zero=P({})
def poly(q):return q if isinstance(q,P) else P({(0,0,0):q})
v,y,z=[P({tuple(int(i==j) for i in range(3)):1}) for j in range(3)]
r=(1-v)/2
S=6*r**5-15*r**4+10*r**3
for t in (-1,1):
    assert S.at(t,0,0)==poly((1-t)//2)
    assert not S.der(0).at(t,0,0) and not S.der(0).der(0).at(t,0,0)
a=(zero,1-S,-S)
b=(zero,S,1-S)
d2=(1-S)**2+S**2
assert not d2-Q(1,2)-2*(S-Q(1,2))**2
X=(1-S)*y-S*z
Y=S*y+(1-S)*z
phi=v**3/6+2*(Y**2-X**2)+(X**3+Y**3)/6
Z=y**3
H=4*y**3+3*y**4/4
assert H.der(1)==(4+y)*Z.der(1)
D=z-Z
I=2*y**6+9*y**7/28
assert I.der(1)==H*Z.der(1)
V=2*y**2+y**3/6+H*D+I-2*D**2-D**3/6
V0=2*y**2+y**3/6-2*z**2-z**3/6
assert min(j+k for i,j,k in V-V0)==4
def dot(x,w):return sum(a*b for a,b in zip(x,w))
def plane(q,v0,z0):return [f.at(v0,y,z0) for f in q]

for curved,potential in enumerate([phi,phi+S*(V-V0)]):
    flux=[potential.der(i) for i in range(3)]
    hess=[[f.der(k) for k in range(3)] for f in flux]
    for d,s,j in [(a,-4*d2,d2**3),((one,zero,zero),v,one),(b,4*d2,d2**3)]:
        for row,comp in zip(hess,d):
            assert dot([q.at(v,0,0) for q in row],d)==s*comp
        third=sum(hess[i][l].der(k).at(v,0,0)*d[i]*d[l]*d[k]
                  for i,l,k in product(range(3),repeat=3))
        assert third==j
    q=dot((v,y,z),flux)-potential
    for k in range(3):
        assert q.der(k)==dot((v,y,z),hess[k])
    assert plane(flux,1,z)==[one/2,-4*y+y**2/2,4*z+z**2/2]
    for t in (-1,1):
        assert plane(hess[0],t,z)==[poly(t),zero,zero]
    if curved:
        assert plane(flux,-1,Z)==[one/2,4*y+y**2/2,H]
        assert 2*Z.der(1)==6*y*y
    else:
        assert plane(flux,-1,z)==[one/2,4*y+y**2/2,-4*z-z**2/2]
        assert [f.at(-1,-y,0) for f in flux]==plane(flux,1,0)
        assert q.at(-1,-y,0)-q.at(1,y,0)==-2*one/3+4*y**2-2*y**3/3
    print('curved =',curved,'potential terms =',len(potential),
          'eigenvectors, cubic tests, flux planes and entropy identities: OK')
# Algebra of the outer block in the divided Hugoniot derivative.
B=[[q.at(v,0,0) for q in row[1:]] for row in hess[1:]]
for s in [(v+1)/2,(v-1)/2]:
    assert (B[0][0]-s)*(B[1][1]-s)-B[0][1]*B[1][0]==s**2-16*d2**2
print('axis divided Jacobian outer determinant = sigma^2 - 16 d^4, at most -3 on both arcs')
print('all polynomial identities passed')
