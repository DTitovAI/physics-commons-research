"""Exact certificate for the range-two linear functional in proof.md.
Python 3.9+, standard library. Run with assertions enabled.
"""
from fractions import Fraction as Q
from itertools import product, combinations_with_replacement

def box(d):
    return list(product(range(-d,d+1),repeat=2))

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def transpose(A):
    return list(zip(*A))

def mv(A,v):
    return [dot(row,v) for row in A]

def solve(A,b):
    n=len(b)
    T=[list(map(Q,row))+[Q(t)] for row,t in zip(A,b)]
    for j in range(n):
        k=next(i for i in range(j,n) if T[i][j])
        T[j],T[k]=T[k],T[j]
        T[j]=[x/T[j][j] for x in T[j]]
        for i in range(n):
            if i!=j:
                T[i]=[x-T[i][j]*y for x,y in zip(T[i],T[j])]
    v=[row[-1] for row in T]
    assert mv(A,v)==list(b)
    return v

orbits=list(combinations_with_replacement(range(3),2))
groups=[[n for n in box(2) if tuple(sorted(map(abs,n)))==o] for o in orbits]
assert sorted(sum(groups,[]))==box(2)
def functional(fn):
    return [sum(fn(x,y) for x,y in group) for group in groups]
def evaluation(x,y):
    # cos(theta)=x, cos(phi)=y. Odd parts cancel in each orbit.
    X=[1,x,2*x*x-1]
    Y=[1,y,2*y*y-1]
    return functional(lambda k,l:X[abs(k)]*Y[abs(l)])

H=[evaluation(1,1),functional(lambda x,y:-x*x),evaluation(-1,1),
   evaluation(Q(5,12),Q(5,12)),evaluation(0,-1),evaluation(-1,-1)]
w=[Q(7,16),Q(1,8),-Q(3,32),Q(0),-Q(1,16),-Q(1,64)]
assert dot(H[0],w)==0
# Stack real and imaginary parts of the 144 exterior Cauchy rows.
M=[]
for a,b in box(6):
    if max(abs(a),abs(b))<=2:continue
    M.append(functional(lambda x,y:Q(a-x,(a-x)**2+(b-y)**2)))
    M.append(functional(lambda x,y:Q(b-y,(a-x)**2+(b-y)**2)))
assert len(M)==288
Mw=mv(M,w)
Gw=mv(transpose(M),Mw)
cost=dot(Mw,Mw)
assert cost==dot(w,Gw)
lam=solve(transpose(H),Gw)
assert lam[2]>0 and lam[3]<0 and lam[4]>0 and lam[5]>0
L=Q(32,9)
# 1 + L (2 lambda_1 a + 2 lambda_3 - cost) >= (1603/3200) a.
def slack(a):
    return 1+L*(2*lam[1]*a+2*lam[3]-cost)-Q(1603,3200)*a
assert slack(0)>Q(9,10) and slack(2)>Q(3,10**6)
def interval(x):
    m=x*10**9
    j=m.numerator//m.denominator
    assert j<=m<j+1
    return (j,j+1)
print('Orbit order:',orbits)
print('Cauchy rows:',len(M)//2)
print('Enclosures below in units of 1e-9, lower inclusive and upper exclusive.')
print('lambda:',[interval(x) for x in lam])
print('cost:',interval(cost))
print('affine slack at 0, 2:',interval(slack(0)),interval(slack(2)))
print('PASS. Range-two rational certificate checked. The analytic argument is in proof.md.')
