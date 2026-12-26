"""Reproduce small examples in the paper. All matrix entries are rational."""
from fractions import Fraction as Q
from itertools import product
from math import comb

def indices(d,r):
    return sorted((a for a in product(range(r+1),repeat=d) if sum(a)<=r),
                  key=lambda a:(sum(a),a))

def rank(rows):
    basis={}
    for row in rows:
        v=list(map(Q,row))
        for i in range(len(v)):
            if not v[i]: continue
            if i in basis:
                v=[a-v[i]*b for a,b in zip(v,basis[i])]
            else:
                basis[i]=[a/v[i] for a in v]
                break
    return len(basis)

def dual(d,r,vecs,equations):
    # Entries are derivatives at zero, including the constant coefficient.
    A=indices(d,r)
    V=[[v(a) for a in A] for v in vecs]
    D=[[row.get(a,0) for a in A] for row in equations]
    assert rank(D)==len(D) and rank(V)+rank(D)==len(A)
    assert all(sum(x*y for x,y in zip(v,f))==0 for f in D for v in V)

def shift(d,k,equations,homogeneous=False):
    # Free derivatives of degree <= k after all equations and their derivatives.
    A=indices(d,k)
    if homogeneous:A=[a for a in A if sum(a)==k]
    rows=[]
    for b in indices(d,k):
        for h in equations:
            row=[h.get(tuple(x-y for x,y in zip(a,b)),0) for a in A]
            if any(row):rows.append(row)
    return len(A)-rank(rows)

# Haah frame, height two. x,y are the two orthonormal planar coordinates.
H=[{(0,0,1):1},{(2,0,0):1,(0,2,0):1},
   {(1,0,1):1},{(0,1,1):1},{(0,0,2):1}]
dual(3,2,[lambda a,v=v:v.get(a,0) for v in
    [{(0,0,0):1},{(1,0,0):1},{(0,1,0):1},{(1,1,0):1},
     {(2,0,0):2,(0,2,0):-2}]],H)
assert all(shift(3,k,H,True)==2 for k in range(1,9))
assert shift(3,3,H+[{a:1} for a in indices(3,3) if sum(a)==3],True)==0
print('Haah harmonic layers 1..8: dimension 2 each; all cubic tests remove layer 3')

# Generic threshold: coordinate powers versus an exceptional pencil in the plane.
for d,r in [(1,3),(2,2),(2,3),(3,2)]:
    pure=[{tuple(r*int(i==j) for j in range(d)):1} for i in range(d)]
    k=d*(r-1)+1
    assert shift(d,k-1,pure,True)==1
    assert shift(d,k,pure,True)==0
    assert shift(d,k,pure[:-1],True)>0
assert shift(2,3,[{(2,0):1},{(1,1):1}],True)==1
print('Homogeneous boundary degree and exceptional two-constraint plane checked')

# Mixed coefficients through t^6. A derivative of order (i,j,k) yields
# t^(i+2j+3k) (1+t^3)^k. No truncation above 6 can change the low jets.
def curve(a,n):
    i,j,k=a
    return sum(comb(k,l) for l in range(k+1) if i+2*j+3*k+3*l==n)
I=[{(0,1,0):1,(2,0,0):-1},{(0,0,1):1,(1,1,0):-1,(0,0,2):-1},
   {(1,0,1):1,(0,2,0):-1}]
dual(3,2,[lambda a,n=n:curve(a,n) for n in range(7)],I)
assert shift(3,6,I)==7 and shift(3,7,I)==7
assert rank([[curve(a,n) for a in indices(3,6)] for n in range(7)]
            +[[int(a[0]+a[1]==0) for a in indices(3,6)]])==8
print('Mixed isolated point: 7 polynomials plus independent exponential')
J=[{(0,1):1,(2,0):-1}]
dual(2,2,[lambda a,n=n:int(a[0]+2*a[1]==n) for n in range(5)],J)
assert all(shift(2,k,J)==k+1 for k in range(9))
print('Mixed heat curve: polynomial dimensions 1..9 through degrees 0..8')
print('PASS')
