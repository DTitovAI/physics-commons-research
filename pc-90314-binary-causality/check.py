"""Finite diagnostics for the two-slot process. Standard library, Python 3.9+."""
from math import sqrt
from fractions import Fraction as F
from random import Random
from itertools import product
from collections import deque

rng = Random(90314)
eps = 2e-10
edge = 1/sqrt(2)
bits = [(0,0),(0,1),(1,0),(1,1)]
assert 1 - 2*F(3,5)**2 == F(7,25)
assert 2 - 4*F(3,5) == -F(2,5)
for s,r in product([-1,1],repeat=2):
    # 4W in each block has upper right entry t*(s-ir).
    assert ((s-1j*r)*(s+1j*r)) == 2
    # Off-diagonal entries in the PSD witness partial traces after division by 2.
    for b in (-s,1j*r):
        assert b*b.conjugate() == 1
print("t=3/5, even block determinant of 4W = 7/25, witness = -2/5")
# Coefficients of Turturean-Bao, Eq. (9), in the sign-block order.
R=[F(20+10*s+10*r+5*s*r,80) for s,r in product([1,-1],repeat=2)]
assert R==[F(i,16) for i in (9,3,3,1)]
assert (min(R)+F(3,20)/4)/2==F(4,80)
assert F(3,20)<2*F(3,5)-1
assert F(6,5)**2 < 2
print("White noise ratio sufficient for Eq. (9): 3/20, below 1/5 < sqrt(2)-1")

def dot(u,v):
    return sum(a.conjugate()*b for a,b in zip(u,v))

def unit(v):
    scale = sqrt(dot(v,v).real)
    assert scale > 1e-10
    return [x/scale for x in v]

def sample(n):
    return [complex(rng.gauss(0,1),rng.gauss(0,1)) for i in range(n)]

def basis(n,kind):
    ident = [[float(i==j) for j in range(n)] for i in range(n)]
    if kind == 0:
        return ident
    if kind == 1:
        # Pairs of Fourier-type Bell vectors, with imaginary relative phase.
        d=n//2
        return [[(ident[i][k]+s*1j*ident[d+(i+1)%d][k])/sqrt(2)
                 for k in range(n)] for i in range(d) for s in (1,-1)]
    out=[]
    for i in range(n):
        v=sample(n)
        for _ in range(2):
            for u in out:
                a=dot(u,v)
                v=[x-a*y for x,y in zip(v,u)]
        out.append(unit(v))
    return out

def lab(d,setting):
    # Coarse graining and a local quantum output equal to the sign label.
    return [(a%3, rng.choice([-1,1]), vec) for a,vec in enumerate(basis(2*d,setting))]

def solve(p,alpha,beta):
    # Source 0, cells 1..9, rows 10..12, columns 13..15, sink 16.
    R=range(3)
    cap=[[0.0]*17 for _ in range(17)]
    for a,b in product(R,repeat=2):
        j=1+3*a+b
        cap[0][j]=max(0,p[a,b])
        cap[j][10+a]=cap[j][13+b]=2.
    for i in R:
        cap[10+i][16]=alpha[i]/2
        cap[13+i][16]=beta[i]/2
    while True:
        par={0:None}
        q=deque([0])
        while q and 16 not in par:
            i=q.popleft()
            for j,c in enumerate(cap[i]):
                if c>1e-14 and j not in par:
                    par[j]=i
                    q.append(j)
        if 16 not in par:
            break
        path=[]
        j=16
        while j:
            path.append((par[j],j))
            j=par[j]
        f=min(cap[i][j] for i,j in path)
        for i,j in path:
            cap[i][j]-=f
            cap[j][i]+=f
    for a,b in product(R,repeat=2):
        j=1+3*a+b
        assert abs(cap[10+a][j]+cap[13+b][j]-p[a,b])<eps
    for i in R:
        assert abs(2*sum(cap[10+i][1+3*i+b] for b in R)-alpha[i])<eps
        assert abs(2*sum(cap[13+i][1+3*a+i] for a in R)-beta[i])<eps

def trial(d,psi,labA,labB,t):
    base={}
    tab={}
    mm=[]
    for a,s,u in labA:
        for b,r,v in labB:
            # c_ij = <u,v|ij,psi>, with u and v on input plus local ancilla.
            c=[sum(u[i*d+k].conjugate()*v[j*d+l].conjugate()*psi[k*d+l]
                   for k,l in product(range(d),repeat=2)) for i,j in bits]
            # Pair the full local effects with the four-by-four output block.
            w=[[(1 if i==j else 0) for j in range(4)] for i in range(4)]
            w[0][3]=t*(s-1j*r)
            w[3][0]=w[0][3].conjugate()
            q=sum(c[i]*w[i][j]*c[j].conjugate() for i,j in product(range(4),repeat=2))/4
            assert abs(q.imag)<eps and q.real>=-eps
            base[a,b]=base.get((a,b),0)+dot(c,c).real/4
            tab[a,b]=tab.get((a,b),0)+q.real
            mm.append((a,b,s,r,c))
    R=range(3)
    for a,b in product(R,repeat=2):
        base.setdefault((a,b),0)
        tab.setdefault((a,b),0)
    assert abs(sum(tab.values())-1)<eps
    al=[sum(base[a,b] for b in R) for a in R]
    be=[sum(base[a,b] for a in R) for b in R]
    solve(tab,al,be)
    def on(mask,num):
        return bool(mask & (1<<num))
    for A,B in product(range(8),repeat=2):
        p=sum(q for (a,b),q in tab.items() if on(A,a) and on(B,b))
        z=sum(q for (a,b),q in base.items() if on(A,a) and on(B,b))
        cost=sum(al[a] for a in R if on(A,a))+sum(be[b] for b in R if on(B,b))
        assert p<=cost/2+eps
        # Recompute the signed correction solely on disjoint mismatch cells.
        delta=0
        even=odd=0
        for a,b,s,r,c in mm:
            if on(A,a) != on(B,b):
                even+=abs(c[0])**2+abs(c[3])**2
                odd+=abs(c[1])**2+abs(c[2])**2
                w=c[0]*c[3].conjugate()
                delta-=2*t*(s*w.real if on(A,a) else r*w.imag)
        assert abs(4*(p-z)-delta)<eps
        assert abs(even+odd-4*(cost-2*z))<eps
        assert abs(delta)<= (even+odd)/2+eps
    return al,be

count=0
for d in [1,2,3,4]:
    for k in range(3):
        psi=unit([float(i==j and (k==0 or i<=(d-1)//2))
                  for i,j in product(range(d),repeat=2)]) if k<2 else unit(sample(d*d))
        aa=[lab(d,i) for i in range(5)]
        bb=[lab(d,i) for i in range(5)]
        al,be={},{}
        for t,x,y in product([0.5,0.6,edge],range(5),range(5)):
            a,b=trial(d,psi,aa[x],bb[y],t)
            for saved,key,vec in ((al,x,a),(be,y,b)):
                ref=saved.setdefault(key,vec)
                assert max(abs(r-s) for r,s in zip(ref,vec))<eps
            count+=1
print(count,"normalizations and transport plans with common first marginals")
print(64*count,"rectangles and mismatch identities, including null events")
# Noncausal control I + (Z_Aout Z_Bin + Z_Ain X_Bin Z_Bout)/sqrt(2)
# divided by four. Alice measures Z and sends bit x. In the receive branch
# Bob measures Z. In the send branch he measures X and sends outcome xor y.
score=[0.,0.]
for x,y,a,b in product([0,1],repeat=4):
    # score[0] has guess b=x. score[1] has guess a=y.
    rec=(1+edge*(-1)**(x+b))/4
    send=(1+edge*(-1)**(a+b+(b^y)))/4
    if b==x:
        score[0]+=rec/4
    if a==y:
        score[1]+=send/4
assert min(score)>.75 and max(abs(q-(1+edge)/2) for q in score)<eps
# Rectangle all Alice outcomes by Bob's correct answer, with baseline marginals.
assert score[0]>(1+.5)/2
print("Noncausal control violates the baseline cut and game bound:",round(sum(score)/2,9))
