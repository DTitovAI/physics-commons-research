"""Exact algebra in the material identities, plus a direct shear diagnostic.
Python 3.9+, standard library. All algebraic tests run with integer coefficients.
"""
from collections import defaultdict
from math import exp, expm1
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Assertions required")

class Poly(dict):
    def __add__(self,other):
        d=defaultdict(int,self)
        for k,v in poly(other).items():
            d[k]+=v
        return Poly((k,v) for k,v in d.items() if v)
    __radd__=__add__
    def __neg__(self):
        return Poly((k,-v) for k,v in self.items())
    def __sub__(self,other):
        return self+(-poly(other))
    def __rsub__(self,other):
        return poly(other)+(-self)
    def __mul__(self,other):
        d=defaultdict(int)
        for k,v in self.items():
            for j,w in poly(other).items():
                d[tuple(sorted(k+j))]+=v*w
        return Poly((k,v) for k,v in d.items() if v)
    __rmul__=__mul__

def poly(x):
    if isinstance(x,Poly):return x
    assert type(x)==int
    return Poly({():x}) if x else Poly()
def var(x):return Poly({(x,):1})
def mat(x):return tuple(var(x+str(k)) for k in range(4))
def tr(A):
    a,b,c,d=A
    return a,c,b,d
def plus(*args):return tuple(sum(row) for row in zip(*args))
def mul(A,B):
    a,b,c,d=A
    e,f,g,h=B
    return (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
def scale(s,A):return tuple(s*x for x in A)
def sub(A,B):return plus(A,scale(-1,B))
def cof(A):
    a,b,c,d=A
    return d,-c,-b,a
def det(A):return A[0]*A[3]-A[1]*A[2]
I=tuple(map(poly,(1,0,0,1)))
D,H,A,R,S,G,bt=(mat(j) for j in 'DHARSGb')
p,k=var('p'),var('k')
F=plus(I,D)
assert cof(F)==plus(I,cof(D))
assert mul(F,tr(cof(F)))==scale(det(F),I)
assert det(F)==1+D[0]+D[3]+det(D)
def T(V):return sub(mul(V,A),scale(p,cof(V)))
direct=sub(sub(mul(F,plus(A,R)),scale(p,cof(F))),sub(A,scale(p,I)))
assert direct==plus(T(D),mul(F,R))
flux=plus(mul(S,bt),scale(k,direct))
dS=sub(plus(G,tr(G),mul(G,S),mul(S,tr(G))),S)
dBt=scale(-1,mul(tr(G),bt))
df=plus(mul(dS,bt),mul(S,dBt),scale(-k,direct),
        scale(k,sub(mul(H,plus(A,R)),scale(p,cof(H)))))
assert df==plus(scale(-1,flux),mul(plus(G,tr(G),mul(G,S)),bt),
                scale(k,plus(T(H),mul(H,R))))
assert mul(sub(mul(F,tr(F)),I),cof(F))==sub(scale(det(F),F),cof(F))
print('Polynomial tests: cofactor, inverse, volume, flux, differentiated flux and predictor passed')

# Exact shear integral. For s=K*a, the integral of (1-z)*exp(-s*z)
# has primitive exp(-s*z)*((z-1)/s+1/s^2). Check its derivative.
s,z=var('s'),var('z')
assert s-s*(s*(z-1)+1)==s*s*(1-z)
print('Shear primitive checked algebraically')
for a,K in [(Q(1),Q(2)),(Q(3,5),Q(40)),(Q(7,4),Q(128))]:
    for e in (Q(0),Q(1,300),Q(1,2)):
        x=1/(a*K)
        dyn=-(1-x*(1-e))/a
        assert K*(dyn+1/a)==(1-e)/a**2
        assert K*K*(dyn+1/(a+1/K))==1/(a*a*(a+1/K))-K*e/(a*a)
print('Exact shear identities: 9 rational cases passed')
print('Shear diagnostic a=1, unit coefficient, K and scaled errors')
for K in (16,64,256,1024):
    dyn=-1-expm1(-K)/K
    print(K,format(K*(dyn+1),'.8f'),format(K*K*(dyn+1/(1+1/K)),'.8f'))
