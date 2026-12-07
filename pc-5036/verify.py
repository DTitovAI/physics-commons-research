"""Small independent instances of the analytic lemmas, not a factoring benchmark."""
from fractions import Fraction as F
from math import gcd, isqrt
from itertools import combinations
import numpy as np

c=F(1,64)
eps=F(1,4096)
good=(1-eps)/(4*c*c)
bad=(F(1,4)+eps*(1+1/c))/c
assert (good,bad)==(F(4095,4),F(1089,64))
assert (good-bad)/(good+bad)>F(96,100)
print('Worst guaranteed signed expectation at least', (good-bad)/(good+bad))

def prime(n):return n>1 and all(n%i for i in range(2,isqrt(n)+1))
pairs=0
for k in (5,6,7):
    primes=[p for p in range(2**(k-1),2**k) if p%4==3 and prime(p)]
    for p,q in combinations(primes,2):
        N=p*q
        squares={}
        for a in range(1,N):
            if gcd(a,N)==1:squares.setdefault(a*a%N,[]).append(a)
        assert 4*len(squares)==(p-1)*(q-1)
        for y,roots in squares.items():
            assert len(roots)==4
            canon=[a for a in roots if 2*a<N and (pow(a,(p-1)//2,p)==1)==(pow(a,(q-1)//2,q)==1)]
            assert len(canon)==1
            assert sum(1<gcd(canon[0]-a,N)<N for a in roots)==2
            pairs+=1
assert pairs>100
print('Canonical root and factor recovery PASS for',pairs,'modulus-square pairs')

rng=np.random.default_rng(561)
tests=0
for T in (4,8,16):
    for rep in range(16):
        mu=float(c)/T**2
        dim=4
        # Generate a real reflection with the prescribed near-eigenstate
        # and random rotations along the clock. The weights break that basis.
        a=float(eps)*(rep/15)
        u=np.array([a**.5,(1-a)**.5,0,0])
        match=(-1)**rep
        V=match*(np.eye(dim)-2*np.outer(u,u))
        gates=[np.linalg.qr(rng.normal(size=(dim,dim)))[0] for _ in range(T-1)]
        P=np.eye(dim)
        for g in gates:P=g@P
        gates.append(V@P.T)
        b=np.eye(T*dim)[0]
        sq={}
        for sign in (-1,1):
            D=np.eye(T*dim)
            for j,g in enumerate(gates):
                r=(j+1)%T
                D[dim*r:dim*(r+1),dim*j:dim*(j+1)]=-(sign if r==0 else 1)*g
            W,M=rng.integers(1,3,size=(2,T*dim))
            A=D.T@(W[:,None]*D)+mu*np.diag(M)
            l=np.linalg.eigvalsh(A)
            assert l.min()>=mu-1e-10 and l.max()<=8+2*mu+1e-10
            sol=np.linalg.solve(A,b)
            sq[sign]=sol@sol/T**3
        assert sq[match]>=float(good)-1e-5
        assert sq[-match]<=float(bad)+1e-5
        assert match*(sq[1]-sq[-1])>.96*(sq[1]+sq[-1])
        tests+=1
print('Two weighted cycles and normalized branch readout PASS for',tests,'small examples')
print('Finite tests do not establish a complexity lower bound.')
