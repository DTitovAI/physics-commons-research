"""Exact Laurent polynomial checks of the weighted Fisher first variation.

A rotation orbit is written in a co-rotating orthonormal frame. There D acts
on scalar components as angular differentiation. We omit the common factor i
from each derivative, since every term has two. Integration picks mode zero.
This tests the variation identity, not the PDE or the analytic inequalities.
"""
from collections import defaultdict
from random import Random

if not __debug__:
    raise SystemExit("Enable assertions")

def polynomial(q):
    return q if isinstance(q, Laurent) else Laurent({0:q})

class Laurent(dict):
    def __add__(self,y):
        a=defaultdict(int,self)
        for k,c in polynomial(y).items():
            a[k]+=c
        return Laurent({k:c for k,c in a.items() if c})
    __radd__=__add__
    def __mul__(self,y):
        a=defaultdict(int)
        for k,c in self.items():
            for l,b in polynomial(y).items():
                a[k+l]+=c*b
        return Laurent({k:c for k,c in a.items() if c})
    __rmul__=__mul__
    def __neg__(self):return self*(-1)
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return (-self)+x
    def __pow__(self,n):
        assert n>=0
        y=polynomial(1)
        for _ in range(n):y=y*self
        return y
    def D(self):return Laurent({k:k*c for k,c in self.items() if k})
    def mean(self):return self.get(0,0)

rng=Random(669)
def wave():
    a=Laurent()
    for k in range(1,5):
        a[k]=a[-k]=rng.randint(-3,3)
    a[0]=rng.randint(-4,4)
    return a

def form(g,W,h):
    return sum(g[i]*W[i][j]*h[j] for i in range(2) for j in range(2))
def deriv(W):return [[x.D() for x in row] for row in W]

mutations=[0,0,0,0]
for case in range(45):
    n=4+case%5
    P=wave()+40
    B=[wave(),wave()]  # derivatives of P along two transported directions
    a=3+case
    b=[rng.randint(-4,4),rng.randint(1,5)]  # components of the derivative of a
    W=[[wave()+90,wave()],[None,wave()+90]]
    W[1][0]=W[0][1]
    dW=deriv(W)
    # F=P^n, g=G/P, p=p0/P, Dg=Q/P^2.
    G=[n*x for x in B]
    p0=n*P.D()
    Q=[x.D()*P-x*P.D() for x in G]
    # D^2F=P^(n-2) T, computed before integrating by parts.
    T=n*((n-1)*P.D()**2+P*P.D().D())
    assert not ((P**n).D().D()-P**(n-2)*T)
    # D^2 of n P^(n-1) B divided by P^(n-3), by direct expansion.
    U=[n*((n-1)*(n-2)*P.D()**2*x+(n-1)*P*P.D().D()*x+
          2*(n-1)*P*P.D()*x.D()+P**2*x.D().D()) for x in B]
    assert all(not ((x*P**(n-1)).D().D()-P**(n-3)*y) for x,y in zip(G,U))
    plain=P**(n-4)*(2*form(G,W,[bi*P*T+a*y for bi,y in zip(b,U)])-a*T*form(G,W,G))
    terms=[-2*a*P**(n-4)*form(Q,W,Q),
           -2*p0*P**(n-3)*form(b,W,Q),
           -2*p0*P**(n-2)*form(b,dW,G),
           a*P**(n-2)*form(G,deriv(dW),G)]
    assert plain.mean()==sum(terms).mean()
    for i,term in enumerate(terms):
        mutations[i]+=int(term.mean()!=0)
assert min(mutations)>40
print("Exact weighted angular identities",case+1)
print("Detected deletions of the four terms",*mutations)

# Failure would also occur if the weak and logarithmic weights were mismatched.
from fractions import Fraction as R
chi=R(3,2)
assert 2*chi-4==-1
assert -(2*chi+2)+1+(2+chi)==-R(1,2)
assert 3**2<19
for n in range(3,80):
    alpha=R(1,n)
    m=n+1
    k=2*m+6
    assert k-1+m*alpha>=k and k-1-2*m>=0
print("Entropy, dyadic and localization exponents passed")
