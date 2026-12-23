"""Finite diagnostics for the weighted self-test proof. Python standard library."""
from math import sqrt, pi
from cmath import exp
from random import Random
from itertools import product
assert __debug__
rng=Random(90575)
def plus(*args):
    return [[sum(t) for t in zip(*row)] for row in zip(*args)]
def mul(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]
def scale(c,a):return [[c*x for x in r] for r in a]
def dag(a):return [[x.conjugate() for x in r] for r in zip(*a)]
def kron(a,b):return [[x*y for x in ra for y in rb] for ra in a for rb in b]
def eye(n):return [[int(i==j)for j in range(n)] for i in range(n)]
def err(a,b):return max(abs(x-y) for u,v in zip(a,b) for x,y in zip(u,v))
def equ(a,b):
    assert err(a,b)<2e-10
def col(x):return [[v] for v in x]
def ref(n):
    z=col([complex(rng.random()-.5,rng.random()-.5) for _ in range(n)])
    return plus(eye(n),scale(-2/mul(dag(z),z)[0][0],mul(z,dag(z))))
def sq(x):return mul(x,x)
def identity(Z,S,A,B,g):
    I=eye(len(Z))
    H=scale(.5,plus(A,B))
    D=scale(.5,plus(A,scale(-1,B)))
    C=scale(.5,plus(mul(Z,S),mul(S,Z)))
    M=plus(scale(g,Z),scale(2,mul(Z,H)),scale(2,mul(S,D)))
    t=(4-g*g)/8
    N=scale(.25,plus(sq(M),scale(-4-g*g,I)))
    rhs=plus(scale(4*t*t,sq(C)),scale(4,mul(plus(I,scale(-1,sq(C))),sq(plus(sq(D),scale(-t,I))))))
    equ(plus(scale((4+g*g)**2/16,I),scale(-1,sq(N))),rhs)
    return M
for j in range(40):
    i=eye(2)
    k=eye(3)
    identity(kron(i,ref(3)),kron(i,ref(3)),kron(ref(2),k),kron(ref(2),k),rng.uniform(-1.99,1.99))
print("40 nonideal tilted identities on 2 x 3 passed")
X=[[0,1],[1,0]]
Y=[[0,-1j],[1j,0]]
Z=[[1,0],[0,-1]]
i=eye(2)
for f in [-1,1]:
    R=[X,scale(f,Y),scale(1/sqrt(2),plus(X,scale(f,Y)))]
    S=[dag([[v.conjugate() for v in row]for row in m]) for m in R]
    equ(S[1],scale(-f,Y))
    for ratio in [1e-4,.2,.75,1,3,50]:
        a=1/sqrt(1+ratio**2)
        b=a*ratio
        psi=col([a,0,0,b])
        s=2*a*b
        rho=1/sqrt(1+s*s)
        for r,u in zip(R,S):
            A,B=[kron(plus(scale(rho,Z),scale(h*s*rho,r)),i) for h in [1,-1]]
            M=identity(kron(i,Z),kron(i,u),A,B,2*(a*a-b*b)*rho)
            equ(mul(M,psi),scale(4*rho,psi))
        G=[[mul(dag(psi),mul(kron(r,u),psi))[0][0]/s for u in S] for r in R]
        v=1/sqrt(2)
        equ(G,[[1,0,v],[0,1,v],[v,v,1]])
    equ(mul(scale(-1j,mul(R[0],R[1])),col([1,0])),col([f,0]))
    equ(mul(scale(1j,mul(S[0],S[1])),col([1,0])),col([f,0]))
print("36 ideal tilt saturations, 12 real Gram matrices and both flag conventions passed")
# Without the third flip, commuting X tensor I and X tensor Z have zero
# averaged cross term on a maximally mixed spectator, but do not anticommute.
A,B=kron(X,i),kron(X,Z)
assert sum(mul(A,B)[j][j] for j in range(4))==0
assert err(sq(scale(1/sqrt(2),plus(A,B))),eye(4))>.9
# Two planes sharing just one line. Opposite flags have identical phase ratios.
omega=exp(2j*pi/3)
ss=[omega**j for j in range(3)]
for f in [-1,1]:
    rs=[z**f for z in ss]
    rt=[z**(-f) for z in ss]
    assert abs(sum(z.conjugate()*w for z,w in zip(rs,rt)))<1e-12
    assert abs(sum(z.conjugate()*z for z in rs)-3)<1e-12
# Nonorthogonal complementary directions: eliminate the bilinear slope.
for kappa in [1,.37+.21j,.0001j]:
    vals=[(1.3+z*.72-z.conjugate()*kappa*(2+.5j)) for z in [1,-1,1j,-1j]]
    extracted=((vals[2]-vals[3])/(2j)-(vals[0]-vals[1])/2)/2
    assert abs(extracted-kappa*(2+.5j))<1e-12
print("two sharing-line geometries and missing-third-flip negative control passed")
# Joint parent = b tensored with a weighted auxiliary matrix.
# Select b by a fixed right multiplier, without dividing by a physical weight.
b=col([.6,.8j])
for t in [0,1e-80,1e-14,.001,.4]:
    W=[[sqrt(1-t*t),0],[0,t]]
    F=kron(b,W)
    augmented=[row+[rng.random()] for row in F]
    equ(mul(augmented,[[1,0],[0,1],[0,0]]),F)
    assert abs(sum(abs(x)**2 for row in F for x in row)-1)<1e-12
    if t==1e-14:assert abs(t*t-1e-28)<1e-40 and 1/t>1e12
print("5 weighted column checks including a vanished direction passed")
print("finite checks passed")
