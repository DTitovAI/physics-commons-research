"""Independent finite checks, Python 3 with NumPy. No parameter fitting."""
import numpy as np
from numpy.polynomial.legendre import leggauss

def evolve(K, A, t):
    e, v = np.linalg.eigh(K)
    u = (v*np.exp(1j*t*e))@v.conj().T
    return u@A@u.conj().T

def comm(x,y):
    return 1j*(x@y-y@x)

def size(a):
    return np.linalg.norm(a)

def assert_small(e):
    assert e < 2e-11, e

def fields():
    p = [np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
    r = np.eye(2)
    return [[np.kron(np.kron(x if i==0 else r,x if i==1 else r),x if i==2 else r)
             for x in p] for i in range(3)]

m = fields()
I=np.eye(8)
q,w=leggauss(18)
def integrate(f,t):
    return sum(0.5*t*b*f(0.5*t*(1+a)) for a,b in zip(q,w))
F = 0.01*m[0][0]@m[2][2]
A0 = 0.13*m[0][0]@m[1][0]+0.21*m[1][1]+0.09*m[2][0]
K0 = -m[0][2]+0.22*m[0][1]@m[1][0]+0.33*m[1][2]@m[2][1]-0.9*m[1][2]-0.8*m[2][2]
K = K0+0.037*m[0][1]@m[2][0]
e,v=np.linalg.eigh(K)
o=v[:,0]
def avg(a):
    return (o.conj()@a@o).real
x=m[0][1]-I*avg(m[0][1])
y=m[2][0]-I*avg(m[2][0])
V=0.037*x@y
B=K-V
def jordan(a,b):
    return (a@b+b@a)/2
def pieces(u):
    T=evolve(B,A0,u)
    z,l=comm(x,T),comm(y,T)
    C=0.037*(avg(z)*y+avg(l)*x)
    residual=0.037*(jordan(z-avg(z)*I,y)+jordan(x,l-avg(l)*I))
    assert_small(size(residual+C-comm(V,T)))
    return C,residual

for t in (-0.91,0.74):
    C,R=pieces(t)
    assert size(C)>1e-6 and size(R)>1e-6
    lhs=evolve(K,A0+F,t)
    rhs=evolve(B,A0,t)+evolve(K,F,t)+integrate(
        lambda u:evolve(K,sum(pieces(u)),t-u),t)
    assert_small(size(rhs-lhs))
    def inner(u):
        C,_=pieces(u)
        return evolve(B,C,t-u)+integrate(
            lambda v:evolve(K,comm(V,evolve(B,C,v)),t-u-v),t-u)
    assert_small(size(integrate(inner,t)-
        integrate(lambda u:evolve(K,pieces(u)[0],t-u),t)))
print("3 spins, two signed times: centered field, both Duhamel identities pass")
def derivative(S,D,t):
    return integrate(lambda u:comm(evolve(S,D,u),evolve(S,A0,t)),t)
def second(S,X,Y,t):
    T=evolve(S,A0,t)
    def pair(u,v):
        return comm(evolve(S,X,u),comm(evolve(S,Y,v),T))+comm(
            evolve(S,Y,u),comm(evolve(S,X,v),T))
    return integrate(lambda v:integrate(lambda u:pair(u,v),v),t)
W=F*4
t=0.62
def jet(S):
    return evolve(S,A0,t)+derivative(S,K-S,t)
assert_small(size(jet(B+W)-jet(B)-integrate(
    lambda r:second(B+r*W,W,K-B-r*W,t),1)))
print("order-two jet against ordered nested commutators: pass")

# Off-diagonal transport compared with a central difference of spectral projectors.
A=A0+F
Aev=v.conj().T@A@v
G=np.zeros_like(Aev)
G[1:,0]=-1j*Aev[1:,0]/(e[1:]-e[0])
G[0,1:]=G[1:,0].conj()
G=v@G@v.conj().T
def P(s):
    _,z=np.linalg.eigh(K+s*A)
    return np.outer(z[:,0],z[:,0].conj())
eps=1e-5
assert size((P(eps)-P(-eps))/(2*eps)+comm(G,P(0))) < 1e-8
print("ground-projector derivative sign: pass")
