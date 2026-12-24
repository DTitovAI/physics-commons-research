"""Direct two-colour check of the cut derivative rule on complex words.
Integral complex entries keep the small products exact in binary64.
The rule is polynomial, so unitarity is unnecessary in this test."""
from itertools import product
from math import prod
import json

I = (1,0,0,1)
def star(A):
    return tuple(A[j].conjugate() for j in (0,2,1,3))
def mul(A,B):
    return tuple(A[2*i]*B[j]+A[2*i+1]*B[2+j] for i,j in product(range(2),repeat=2))
def word(L):
    W=I
    for A in L:
        W=mul(W,A)
    return W
def tr(A):
    return A[0]+A[3]
def imaginary(A):
    return tuple((a-b)/(2j) for a,b in zip(A,star(A)))

basis = [tuple(t if i==j else 0 for i in range(4)) for j in range(4) for t in (1,1j)]
X = [(1j,2,0,1), (1,1j,-1,2j), (1-1j,2,1,1j), (2j,0,2,1)]
Y = [(1,1j,1j,0), (1,0,-1j,1), (1j,1,-1,2), (1,2j,3,1j)]
# The entries of X,Y already follow the oriented word.
def test(mask):
    pos = tuple(j for j in range(4) if mask & (1<<j))
    tot = 0
    for mats in product(basis,repeat=len(pos)):
        U,V=list(X),list(Y)
        for j,M in zip(pos,mats):
            U[j]=V[j]=(star(M) if j>=2 else M)
        tot += tr(mul(imaginary(word(U)),imaginary(word(V)))).real
    cuts=(-1,)+pos+(4,)
    target=2**(len(pos)-1)*prod(tr(mul(word(X[i+1:j]),star(word(Y[i+1:j]))))
                                 for i,j in zip(cuts,cuts[1:])).real
    assert tot==target,(mask,tot,target)
    return int(tot)

print(json.dumps(dict(contractions=[test(i) for i in range(1,16)])))
