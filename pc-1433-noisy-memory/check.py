"""Independent 4x4 gate replays plus stress tests, using the standard library."""
from math import pi, sin, cos, sqrt, atan, tan
from fractions import Fraction as Q
from random import Random
from cmath import exp
rng = Random(1433)
rand = rng.random
eps = 2e-11
def adj(X):
    return [[z.conjugate() for z in col] for col in zip(*X)]
def mm(X,Y):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*Y)] for row in X]
def kron(X,Y):
    return [[x*y for x in row for y in line] for row in X for line in Y]
def channel(X,ops):
    mats=[mm(mm(K,X),adj(K)) for K in ops]
    return [[sum(col) for col in zip(*rows)] for rows in zip(*mats)]
I=[[1,0],[0,1]]
def gate(a):
    u,v=cos(a),sin(a)
    return [[1,0,0,0],[0,u,v,0],[0,-v,u,0],[0,0,0,1]]
def loss(r):
    return [[[1,0],[0,r]],[[0,sqrt(max(0,1-r*r))],[0,0]]]
def flip(M):
    return [row[::-1] for row in M[::-1]]
def after(p,h,t,a):
    X=channel(kron([[1-p,0],[0,p]],[[1,0],[0,0]]),[gate(a)])
    # Mixture of down and up channels plus dephasing.
    ks=[kron(K,[[sqrt(1-p),0],[0,sqrt(1-p)]]) for K in loss(h)]
    ks.extend(kron(flip(K),[[sqrt(p),0],[0,sqrt(p)]]) for K in loss(h))
    Y=channel(X,ks)
    deph=[[[sqrt((1+v*t/h)/2),0],[0,v*sqrt((1+v*t/h)/2)]] for v in (1,-1)]
    return channel(Y,[kron(K,I) for K in deph])
def act(X,ops):
    return channel(X,[kron(I,K) for K in ops])
def score(X,b):
    Y=channel(X,[gate(b)])
    return (Y[0][0]+Y[1][1]).real
def rotation():
    x=rand()*pi
    v=sin(x)*exp(2j*pi*rand())
    return [[cos(x),-v.conjugate()],[v,cos(x)]]
def povm(n):
    # Rank one effects from a random pair of orthonormal columns.
    def normalize(col):
        norm=sqrt(sum(abs(u)**2 for u in col))
        return [u/norm for u in col]
    def rnd():return [rand()-.5+1j*(rand()-.5) for _ in range(n)]
    a=normalize(rnd())
    b=rnd()
    c=sum(x.conjugate()*y for x,y in zip(a,b))
    b=normalize([y-c*x for x,y in zip(a,b)])
    return list(zip(a,b))
def classical(M,rows,B):
    worst=best=0
    for u,v in rows:
        L=kron(I,[[u,v]])
        Y=mm(mm(L,M),adj(L))
        w=(Y[0][0]+Y[1][1]).real
        c=Y[1][0]/w
        def reply(b):
            z=sin(b)**2
            # Minimize reply energy minus exchange interference.
            D=2*sqrt(z*(1-z))*abs(c)
            phi=.5*atan(D/z)
            col=[[cos(phi)],[sin(phi)*(c/abs(c) if c else 1)]]
            return score(kron(Y,mm(col,adj(col))),b)
        worst+=reply(B*(.01+.99*rand()))
        best+=reply(B)
    assert worst<=best+eps
    return best
def formulas(p,h,t,A,B):
    z=sin(B)**2
    U,H=sin(A)*sin(B),t*cos(B)*cos(A)
    D=2*(p*H*U)**2/(sqrt(z*z+4*(p*H*U)**2)+z)
    base=1-(1-z)*p*(1-h*h*sin(A)**2)
    rc=D/(p*U*(H+sqrt(H*H-D/p)))
    return base+D,lambda r:base+p*(H*H-max(0,H-r*U)**2),rc,H/U
equator=[(1/sqrt(2),s/sqrt(2)) for s in (1,-1)]
for i in range(400):
    p,h=rand()/2,.05+.94*rand()
    t=h*(1 if i%2 else .01+.99*rand())
    A,B=[pi/4*(1 if i%4==0 else .02+.98*rand()) for j in range(2)]
    M=after(p,h,t,A)
    C,Qopt,rc,cut=formulas(p,h,t,A,B)
    assert 0<rc<min(1,cut) and abs(C-Qopt(rc))<eps
    assert Qopt(rc/2)<C<Qopt((1+rc)/2)
    assert abs(classical(M,equator,B)-C)<eps
    X=after(p,h,t,A*rand())
    assert classical(X,povm(2+i%6),B)<=C+eps
    r=rand()
    for j in (r,0.,1.,rc):
        assert abs(score(act(M,loss(min(cut,j))),B)-Qopt(j))<eps
        if t==h:
            a=A if j<=cut else atan(t/tan(B)/j)
            assert abs(score(act(after(p,h,t,a),loss(j)),B)-Qopt(j))<eps
    # Arbitrary rotations interleaved with damping and additional attenuation.
    f=rand()
    for ops in ([rotation()],loss(r**f),[rotation()],loss(rand()),
                loss(r**(1-f)),[rotation()]):
        X=act(X,ops)
    assert score(X,B*rand())<=Qopt(r)+eps
print('400 thermal two-qubit tests: two attaining policies, adaptive POVMs, interleaved controls')
print('200 of these include a unitary-only coherent realization with no added dissipation')
p,H,U,D=Q(1,2),Q(5,12),Q(1,2),Q(1,48)
assert D*(D+Q(1,2))==(p*H*U)**2
def diff(r):return p*(2*H*U*r-(U*r)**2)-D
assert diff(Q(1,10))<0<diff(Q(1,8))
print('Exact differences at 1/10 and 1/8:',diff(Q(1,10)),diff(Q(1,8)))
X=after(.5,5/6,.25,pi/4)
C=classical(X,equator,pi/4)
d=[score(act(X,loss(r)),pi/4)-C for r in (0,.25,1)]
assert d[0]<0<d[1] and d[2]<0
print('Fixed angles and phase-only memory: differences at amplitudes 0, 1/4, 1 have signs -, +, -')
