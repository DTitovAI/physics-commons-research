"""Exact small checks. Only the Python standard library is used."""
from fractions import Fraction as Q
from itertools import product
from random import Random
ix = range(4)
def mat(f):
    return [[f(i,j) for j in ix] for i in ix]
def mul(a,b):
    return mat(lambda i,j:sum(a[i][s]*b[s][j] for s in ix))
def sub(a,b):
    return mat(lambda i,j:a[i][j]-b[i][j])
def comm(a,b):
    return sub(mul(a,b),mul(b,a))
def diss(a,L):
    T=mat(lambda i,j:L[j][i])
    D=mul(T,L)
    B,C=mul(D,a),mul(a,D)
    G=mul(mul(L,a),T)
    return mat(lambda i,j:G[i][j]-Q(1,2)*(B[i][j]+C[i][j]))
def baths(M,G,p,k,nS,nA):
    out=mat(lambda i,j:Q(0))
    for bit,down,up,nu in [(2,G*(1-p),G*p,nS),(1,k,0,nA)]:
        for rate,L in [(down,mat(lambda i,j:int(i==j-bit and (j&bit)!=0))),
                       (up,mat(lambda i,j:int(i==j+bit and (j&bit)==0))),
                       (nu*Q(1,2),mat(lambda i,j:(1-2*int(bool(i&bit)))*int(i==j)))]:
            D=diss(M,L)
            out=mat(lambda i,j:out[i][j]+rate*D[i][j])
    return out
def stationary(G,p,k,nS,nA,u,v,delta,sigma):
    # Real u,v. Basis 00,01,10,11. Complex matrices stored by parts.
    l=(G+k)/2+nS+nA
    r=2*u*u*l/(l*l+delta*delta)
    s=2*v*v*l/(l*l+sigma*sigma)
    F=p*r/(1+r/G+r/k)
    x,y=p-F/G,F/k
    den=G*k+r*(G+k)
    K=s*(1-x-y)/(1+s*(G+k+4*r)/den)
    x+=(k+2*r)*K/den
    y+=(G+2*r)*K/den
    joint=(G*p*y+K)/(G+k)
    pop=(1-x-y+joint,y-joint,x-joint,joint)
    assert min(pop)>=0 and sum(pop)==1
    A=mat(lambda i,j:pop[i] if i==j else Q(0))
    B=mat(lambda i,j:Q(0))
    H=mat(lambda i,j:(0,delta,0,sigma)[i] if i==j else Q(0))
    I=mat(lambda i,j:Q(0))
    for i,j,a,D in [(1,2,u,delta),(3,0,v,sigma)]:
        I[i][j],I[j][i]=a,-a
        b=a*(pop[j]-pop[i])/(l*l+D*D)
        A[i][j]=A[j][i]=l*b
        B[i][j],B[j][i]=-D*b,D*b
        assert pop[i]*pop[j]>=b*b*(l*l+D*D)
    # Independent full generator, real and imaginary parts of -i[H+iI,A+iB].
    for L,M in [(sub(comm(H,B),comm(A,I)),A),
                (sub(comm(I,B),comm(H,A)),B)]:
        d=baths(M,G,p,k,nS,nA)
        assert all(L[i][j]+d[i][j]==0 for i,j in product(ix,repeat=2))
    return x
def ideal(G,p,k,g,nu):
    R=4*g*g/(G+k+2*nu)
    F=p/(1/G+1/k+1/R)
    return p-F/G,F/k,F,R
n=0
for G,k,p in product([Q(1,3),Q(3)],[Q(1,4),Q(2),Q(5)],[Q(1,5),Q(1,2)]):
    for ns,na,D,S in [(0,0,0,0),(Q(1,3),Q(2,7),3,-2)]:
        x0=stationary(G,p,k,ns,na,1,0,D,S)
        x1=ideal(G,p,k,Q(1),ns+na)[0]
        assert x0>=x1 and (x1==x0)==(D==0)
        for u,v in product([0,Q(-1,3),1],[0,Q(2,7),-1]):
            assert stationary(G,p,k,ns,na,u,v,D,S)>=x0
            n+=1
print('Exact 4x4 stationary matrix tests including both drives:',n)
rng=Random(1427)
def q():return Q(rng.randint(-10,10),7)
cases=[0,0]
for _ in range(2000):
    G,k,g,nu=[Q(1,10)+abs(q()) for _ in range(4)]
    p=rng.choice([Q(1,2),Q(2,5),Q(1,7)])
    x,y,F,R=ideal(G,p,k,g,nu)
    a,d,j,K,w=q(),q(),q(),q(),abs(q())
    adot=j-K-G*a
    ddot=j+K-k*d
    J=F+j
    z=x-y-a-d
    e=1-x-y+a-d
    left=J*z-J**2/R+w*(K*e-K**2/R)
    quad=((1+w)*(G*a*a+k*d*d)+(1-w)*(G+k)*a*d)/2
    loss=((a+d)*(adot+ddot)+w*(d-a)*(ddot-adot))/2
    right=-G*p*a+(w*(1-x-y)-x-y)*K-quad-(j*j+w*K*K)/R
    assert left==right-loss-x*adot+y*ddot
    cases[int(x+y>Q(1,2))]+=1
    assert (G+k)*y<G*p
    m,b=(G+k)/2,(G-k)/2
    assert m-G*p+b*z==k*(1-x-y)-(G-k)*a+b*e
    assert m-G*p>=abs(G*p-b)
    assert ideal(G,p,2*g,g,nu)[0]<=x
assert min(cases)>0
print('Exact pointwise expansion and loss checks, by case:',cases)
