"""Matrix identities, exact detector tests and a rational finite-horizon gap."""
from fractions import Fraction as Q
from math import factorial
from itertools import product

I=[[1,0],[0,1]]
X=[[0,1],[1,0]]
Y=[[0,-1j],[1j,0]]
Z=[[1,0],[0,-1]]
def adj(A):return [[v.conjugate() for v in r] for r in zip(*A)]
def add(*mats):return [[sum(c) for c in zip(*rs)] for rs in zip(*mats)]
def scale(s,A):return [[s*v for v in row] for row in A]
def mul(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def kron(A,B):return [[x*y for x in row for y in col] for row in A for col in B]
def close(A,B):
    assert max(abs(x-y) for a,b in zip(A,B) for x,y in zip(a,b))<1e-12
def test(S):
    # k=1. Expand the Hamiltonian and jump from the cascade directly.
    close(mul(adj(S),S),I)
    B=kron(scale(1j,Y),I)
    A=kron(Z,S)
    L=add(A,B)
    P=mul(adj(B),A)
    H=scale(-.5j,add(P,scale(-1,adj(P))))
    K=mul(adj(L),L)
    Re=scale(.5,add(S,adj(S)))
    Im=scale(-.5j,add(S,scale(-1,adj(S))))
    close(K,add(scale(2,kron(I,I)),scale(2,kron(X,Re))))
    def drift(O):
        return add(mul(adj(L),mul(O,L)),scale(-.5,add(mul(K,O),mul(O,K))),
                   scale(1j,add(mul(H,O),scale(-1,mul(O,H)))))
    close(drift(kron(X,I)),add(scale(-4,kron(X,I)),scale(-4,kron(I,Re))))
    close(drift(kron(Z,I)),add(scale(-2,kron(Z,I)),scale(4,kron(Y,Im))))
    for F in [I,X,Y,Z]:
        close(drift(kron(Y,F)),scale(-1,kron(Y,add(F,mul(adj(S),mul(F,S))))))
for S in (I,X,Y,Z,scale(-1,I),scale(1j,X),
          [[.6,.8j],[.8j,.6]],[[.8j,.6],[.6,.8j]],
          [[.6,-.8],[.8,.6]]):
    test(S)
print('Joint Heisenberg equations from 9 scattering matrices including a passive pump')
for x,z in product([Q(0),Q(1,4),-Q(1,3)],[Q(1,10),Q(-2,5),Q(4,5)]):
    assert x*x+z*z<=1
    alpha=-1/z
    top=(alpha+1)**2*(1+z)/2
    bot=(alpha-1)**2*(1-z)/2
    rate=top+bot
    assert (top-bot)/rate==-z
    assert (alpha+1)*(alpha-1)*x/rate==x
    assert rate*(2*z)**2==4*(1-z*z)
    for U in [0,1,3]:
        u=U*(1 if z>0 else -1)
        dx=-5*x+u*z
        dz=-3*z-u*x+2*z*rate
        assert 2*(x*dx+z*dz)==4-10*(x*x+z*z)
for A in (2,10,100):
    dis=Q(2*A,A*A+1)
    assert 0<dis<1 and dis*(A*A+1)==2*A
print('Exact click sign, coherence, squared radius and balanced start checks')
# k=1, lambda=1, U=2 and T=1/10. Entropies in nats.
T=Q(1,10)
def exp_neg(x):
    assert 0<x<=1
    lo=sum((-x)**n/factorial(n) for n in range(14))
    return lo,lo+x**14/factorial(14)
lo,hi=exp_neg(5*T)
Cmin=Q(4,5)*(1-hi)
Cmax=Q(4,5)*(1-lo)
M2max=Q(16,9)*4*T**3
M2min=M2max*exp_neg(10*T)[0]*(1-4*T**2)
assert 0<M2min<M2max<Cmin*Cmin<Cmax*Cmax<1
# log(2)-s(r) = sum_{j>=1} (r^2)^j/(2j(2j-1)).
def entropy_drop(w):
    partial=sum(w**j/(2*j*(2*j-1)) for j in range(1,13))
    tail=w**13/(26*25*(1-w))
    return partial,partial+tail
lower=entropy_drop(Cmin*Cmin)[0]-entropy_drop(M2max)[1]
upper=entropy_drop(Cmax*Cmax)[1]-entropy_drop(M2min)[0]
print('Certified gap in nats, rounded outward to 1e-6:',lower*10**6//1,-((-upper)*10**6//1))
assert Q(46,1000)<lower<upper<Q(50,1000)
print('PASS')
