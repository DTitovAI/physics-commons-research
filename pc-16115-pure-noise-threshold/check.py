"""Exact finite tests of the witness, net, and scalar bounds. Python 3."""
from fractions import Fraction as F
from itertools import product
from math import factorial
assert __debug__

def grid(h):
    return sorted({(F(2*a*h,h*h+a*a+b*b),F(2*b*h,h*h+a*a+b*b),
                    F(s*(h*h-a*a-b*b),h*h+a*a+b*b))
                   for a,b,s in product(range(-h,h+1),range(-h,h+1),(-1,1))})

for m in range(1,9):
    g=grid(3*m)
    assert len(g)<=2*(6*m+1)**2<=(1+4*m)**3
    assert all(sum(z*z for z in pt)==1 for pt in g)
    assert all(tuple(sign*int(i==j) for j in range(3)) in g
               for sign in (-1,1) for i in range(3))
# Exact squared column check, plus expectation computed by two different sums.
# Small integer complex arithmetic below stays exact in binary64.
def kron(a,b):
    return [[x*y for x in r for y in t] for r in a for t in b]

def dot(a,b):
    return sum(x.conjugate()*y for x,y in zip(a,b))

def matvec(a,x):
    return [sum(i*j for i,j in zip(row,x)) for row in a]

Z=[[1,0],[0,-1]]
L=[[0,2],[0,0]]
for m in range(1,6):
    D=1<<m
    words=list(product((0,1),repeat=m))
    mats=[]
    for word in words:
        op=[[1]]
        for i in word:
            op=kron(op,L if i else Z)
        mats.append(op)
    bits=[(1,1+1j),(2,1j),(1-1j,1),(1,0),(1,2j)][:m]
    v=[1]
    scalars=[]
    for x,y in bits:
        v=[r*s for r in v for s in (x,y)]
        scalars.append((x.conjugate()*x-y.conjugate()*y,2*x.conjugate()*y))
    coeff=[]
    for word in words:
        z=1
        for j,i in enumerate(word):
            z*=scalars[j][i]
        coeff.append(z)
    assert dot(coeff,coeff)==dot(v,v)**2
    # All signs for m<=3, then 16 deterministic patterns.
    for rep in range(1<<D if m<=3 else 16):
        j=rep if m<=3 else (rep*0x9e3779b9)%(1<<D)
        signs=[1-2*((j>>s)&1) for s in range(D)]
        V=[[sum(signs[t]*mats[t][a][b] for t in range(D))
            for b in range(D)] for a in range(D)]
        H=[[F(V[a][b]+V[b][a],2) for b in range(D)] for a in range(D)]
        assert sum(H[i][i] for i in range(D))==0
        col=[r[-1] for r in H]
        assert dot(col[:-1],col[:-1])*4==5**m-1
        assert dot(v,matvec(H,v))==dot(signs,coeff).real
        assert (5**m-1)%4==0
        # Off-diagonal terms in the two trial expectations have opposite sign.
        z=col[:-1]+[0]
        assert matvec(H,z)[-1]==dot(z,z)
    print("Qubits",m,"squared off-diagonal column", (5**m-1)//4)

# A two-qubit contact for t=3. The singlet has correlations -I_3.
# Averaging six opposite axis pairs gives -I_3/3.
axes=[tuple(sign*int(i==j) for j in range(3)) for i in range(3) for sign in (-1,1)]
for i,j in product(range(3),repeat=2):
    assert 3*sum(-a[i]*a[j] for a in axes)==-6*int(i==j)
assert all(sum(a[i] for a in axes)==0 for i in range(3))
print("Two-qubit product contact at 1/3 OK")

m=48
assert sum(F(6**j,factorial(j)) for j in range(12))>5*m
assert sum(F(2**j,factorial(j)) for j in range(4))>4
assert 4+3*m*m//4<m*m
assert 5**m-1>16*m*m*(2**m+1)**2
assert 4*49**2<5*48**2
assert F(1,2**m+1)<F(2,2**m+2)
print("Integer base case m=48, growth, PPT comparison OK")
