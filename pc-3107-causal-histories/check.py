"""Exact small-source checks and a size certificate. Python 3, standard library."""
from fractions import Fraction as F
from itertools import product
from math import factorial
assert __debug__
N=3
weight=[17,F(15,68),F(3,4)]+[F(1,4)]*N+[F(5,4)]*N
def vec(*args):
    return tuple(sum(s*v for s,v in zip(row[::2],row[1::2]))
                 for row in zip(*[([a]*len(weight) if i%2==0 else a)
                                  for i,a in enumerate(args)]))
def ip(x,y):
    return sum(a*b*w for a,b,w in zip(x,y,weight))
def basis(k):
    return tuple(F(i==k) for i in range(len(weight)))
def total(items):
    return tuple(map(sum,zip(*items)))
O,h,r=map(basis,range(3))
zero=vec(0,O)
W=[]; U=[]; V=[]
for i in range(N):
    f,g=basis(3+i),basis(3+N+i)
    c=vec(F(3,17),O,1,h,1,g)
    d=vec(1,r,1,f)
    U.append(vec(1,c,1,d))
    V.append(vec(1,c,-1,d))
    W.append(vec(F(1,17),O,F(-4,5),h,F(4,5),g))
def project(side,i,v):
    w=W[i]
    z=vec(1,side[i],-1,w)
    assert ip(w,w)==1 and ip(z,z)==2 and ip(z,w)==0
    return vec(ip(v,w),w,ip(v,z)/2,z)
def act(side,i,a,v):
    z=project(side,i,v)
    return vec(1,v,-1,z) if a else z
def sgn(side,i,v):
    return vec(2,project(side,i,v),-1,v)
pairs={}
for i,j in product(range(N),repeat=2):
    assert project(U,i,O)==U[i] and project(V,j,O)==V[j]
    assert ip(U[i],U[i])==ip(V[j],V[j])==3
    assert ip(U[i],V[j])==ip(W[i],V[j])==ip(U[i],W[j])==(i==j)
    assert ip(W[i],W[j])==(1 if i==j else F(1,5))
    for a,b in product(range(2),repeat=2):
        z=act(U,i,a,act(V,j,b,O))
        assert z==act(V,j,b,act(U,i,a,O))
        assert ip(z,z)==[[int(i==j),3-(i==j)],[3-(i==j),11+(i==j)]][a][b]
        pairs[i,j,a,b]=z
assert project(U,0,project(V,1,U[2]))!=project(V,1,project(U,0,U[2]))
print('Gram, probabilities and both orders verified on the preparation. Off-state witness verified.')
def table(s):
    A=[vec((-1)**s[i],sgn(U,i,O)) for i in range(N)]
    B=[vec((-1)**s[N+j],sgn(V,j,O)) for j in range(N)]
    ab=[vec((-1)**s[i],sgn(U,i,B[j])) for i,j in product(range(N),repeat=2)]
    return vec(F(1,2**(2*N)),total([O]+A+B+ab))
T={s:table(s) for s in product(range(2),repeat=2*N)}
assert total(T.values())==O
for (i,j,a,b),z in pairs.items():
    assert z==total(t for s,t in T.items() if s[i]==a and s[N+j]==b)
    for k,c in product(range(N),range(2)):
        assert ip(z,pairs[i,k,1-a,c])==0
        assert ip(z,pairs[k,j,c,1-b])==0
print('64 table histories, all two-port cylinders, all one-input exclusions verified.')
patterns=list(product(range(2),repeat=2))
def cell(a,b,y):
    return total(t for s,t in T.items() if s[:2]==(a,b) and s[N+y]==0)
L=[cell(a,b,0) for a,b in patterns]
R=[cell(a,b,1) for a,b in patterns]
assert vec(1,L[0],1,L[2])==zero
assert vec(1,L[0],1,L[1])==W[0] and vec(1,R[0],1,R[2])==W[1]
assert ip(W[0],W[1])==-ip(L[2],R[0])+ip(L[0],R[2])+ip(L[1],R[0])+ip(L[1],R[2])
chars={tuple(((l==i)-(l==j))%3 for l in range(4))
       for i,j in product(range(4),repeat=2) if i!=j}
assert len(chars)==12 and (0,0,0,0) not in chars
out=total(vec(-1 if s[:2]==(0,0) else 1,t) for s,t in T.items())
assert ip(out,out)/17==F(117,68)
print('12 distinct ordered phase characters. Forbidden two-entry sign flip gives mass 117/68.')
p=F(1,2**18)
x=757693*(p+p*p/2)
assert sum(x**j/factorial(j) for j in range(30))>18
print('exp(757693*(p+p^2/2)) > 18, so 18*(1-(1-p)^757693)/17 > 1.')
print('PASS')
