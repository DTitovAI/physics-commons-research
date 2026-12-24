"""A finite positive-kernel test, with a seam, on a two-link sign model."""
from itertools import product
from fractions import Fraction as Q
import json

states=list(product([-1,1],repeat=2))
I=range(4)
def mat(f):
    return [[Q(f(i,j)) for j in I] for i in I]
def mul(a,b):
    return mat(lambda i,j:sum(a[i][k]*b[k][j] for k in I))
def power(a,n):
    b=mat(lambda i,j:i==j)
    for _ in range(n):
        b=mul(b,a)
    return b

K=mat(lambda i,j:2**sum(a==b for a,b in zip(states[i],states[j])))
M=mat(lambda i,j:(i==j)*(2+states[i][0]*states[i][1]))
J=mul(mul(M,K),M)
P=mat(lambda i,j:Q(int(i==j or i+j==3),2))
T=mul(J,P)
assert T==mul(P,J)
assert mul(P,P)==P
p=[x for x,y in states]
f=[Q(3*x+y,4) for x,y in states]
q=[x-y for x,y in zip(p,f)]
def test(N):
    Z=sum(power(T,N)[i][i] for i in I)
    vals=[[],[],[]]
    for j in range(N):
        a=power(J,j)
        b=power(T,N-j)
        w=mat(lambda i,l:a[i][l]*b[l][i]/Z)
        assert sum(map(sum,w))==1
        def corr(x,y):
            return sum(x[i]*y[l]*w[i][l] for i in I for l in I)
        for v,z in zip(vals,[p,f,q]):
            v.append(corr(z,z))
        assert corr(p,f)**2<=corr(p,p)*corr(f,f)
        assert corr(q,q)==corr(p,p)-2*corr(p,f)+corr(f,f)
    for v in vals:
        assert min(v)>0
        for j in range(N):
            assert v[j]<=v[0]
            assert v[0]-v[j]<=j*(v[0]-v[1])
            assert v[j]*v[0]**j>=v[0]*v[1]**j
        for j in range(1,N-1):
            assert v[j]**2<=v[j-1]*v[j+1]
    return str(vals[0][-1])

print(json.dumps({n:test(n) for n in (5,6,7,8,11,12)}))
