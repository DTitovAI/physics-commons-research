"""Exact Pauli checks of the obstruction and the collective variance identity.
An operator is a dict mapping Pauli words to Gaussian integers. The
coefficient sizes here stay much smaller than 2**53, so the complex
representation below is exact. H denotes M times the interaction at J=1.
"""
from fractions import Fraction as F
from math import comb
def plus(*ops):
    c={}
    for op in ops:
        for word,val in op.items(): c[word]=c.get(word,0)+val
    return {k:v for k,v in c.items() if v}
def times(t,A):
    return {k:t*v for k,v in A.items() if t*v}
cycles={'XY':'Z','YZ':'X','ZX':'Y'}
def mul(A,B):
    d={}
    for k,u in A.items():
        for l,v in B.items():
            w=u*v
            out=[]
            for x,y in zip(k,l):
                if x=='I': out.append(y)
                elif y=='I': out.append(x)
                elif x==y: out.append('I')
                elif x+y in cycles: w*=1j;out.append(cycles[x+y])
                else: w*=-1j;out.append(cycles[y+x])
            key=''.join(out)
            d[key]=d.get(key,0)+w
    return {k:v for k,v in d.items() if v}
def comm(A,B): return plus(mul(A,B),times(-1,mul(B,A)))
def twiceD(A,B):return times(-1,comm(A,comm(A,B)))
def expectation(A):
    # r=(I+X/2)/2
    assert all(v.real==int(v.real) and v.imag==0 for v in A.values())
    return sum(F(int(v.real),2**k.count('X')) for k,v in A.items()
               if 'Y' not in k and 'Z' not in k)
def check(m):
    def op(q):
        return {''.join(q.get(j,'I') for j in range(m)):1}
    def collective(c):return plus(*(op({j:c}) for j in range(m)))
    X,Y,Z=[collective(c) for c in 'XYZ']
    A,B=op({0:'Y',1:'Y'}),op({0:'X',1:'X'})
    H=plus(*(op({i:'Y',j:'Z'}) for i in range(m) for j in range(m) if i!=j))
    assert times(2,H)==plus(mul(Y,Z),mul(Z,Y))
    obs=times(1j,comm(H,A))
    target=plus(op({0:'X'}),op({1:'X'}),
                *(op({j:'Y',0:'X',1:'Y'}) for j in range(2,m)),
                *(op({j:'Y',1:'X',0:'Y'}) for j in range(2,m)))
    assert obs==times(2,target) and expectation(obs)==2
    assert twiceD(Z,A)==times(8,plus(B,times(-1,A)))
    assert expectation(twiceD(Z,A))==2
    assert not twiceD(Y,A)
    assert not twiceD(Z,plus(*(mul(s,s) for s in (X,Y,Z))))
    assert twiceD(Z,X)==times(-4,X) and twiceD(Z,Y)==times(-4,Y)
    assert sum((m-2*n+1)*(comb(m,n)-(comb(m,n-1) if n else 0))
               for n in range(0,m//2+1))==2**m
for k in range(2,13):check(k)
print('M=2..12: double commutators, Casimir, interaction and spin dimensions agree')
print('YY derivative for the real product at time 0: s^2 + 2/M')
for k in range(10001):
    z=F(k,400)
    assert F(1,4)-(2*z-4*z*z)==(2*z-F(1,2))**2
print('10001 rational square-completion checks')
