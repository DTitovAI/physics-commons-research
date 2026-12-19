"""Run without -O. Floating point matrices are only proposals for rational certificates."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
import json
import numpy as np
import contact as c
if not __debug__:raise RuntimeError("Assertions required")
def norm(M):return max(sum(map(abs,r)) for r in M)
def dot(X,Y):return sum(a*b for a,b in zip(X,Y))
def I(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def mm(A,B):return [[dot(r,b) for b in zip(*B)] for r in A]
def diff(A,B):return [[a-b for a,b in zip(x,y)] for x,y in zip(A,B)]
def inv(M):
    return [[Q.from_float(float(x)) for x in r] for r in np.linalg.inv(np.asarray(M,dtype=float))]
d=json.loads(Path('witness.json').read_text())
E=list(map(tuple,d['edges']))
P=list(combinations(range(9),2))
assert len(E)==len(set(E))==21 and set(E)<=set(P)
q=[list(map(Q,r)) for r in d['q']]
assert q[0]==[1,0,0,0] and len(q)==9 and max(abs(x) for r in q for x in r)<Q(101,100)
t=Q(d['t']);mu=list(map(Q,d['mu']))
assert len(mu)==21 and min(mu)>Q(1,10000) and max(mu)<Q(3,4) and 0<t<Q(3,4)
z=[Q(0)]*24+[t]+mu
F,J=c.assemble(q,z,E)
B=inv(J)
res=max(abs(dot(r,F)) for r in B)
err=norm(diff(I(46),mm(B,J)))
print('||B||, ||I-BJ||, ||BF|| (diagnostics)',*[float(x) for x in [norm(B),err,res]])
rho=Q(1,10**44)
assert norm(B)<10**5 and err<Q(1,4) and res<rho/2
def phi(r):return 4*r*r/(1+r)**2
lo=Q('0.61196307717412998519607808832266893513849')
hi=lo+Q(1,10**41)
assert phi(lo)<t-rho<t+rho<phi(hi)
D=[];slack=[]
for p,(ix,A,C) in zip(P,c.edges(q,z,P)):
    D.append(C[0])
    assert C[0]>Q(1,10000) and A[0]>phi(lo)*C[0]
    if p not in E:slack.append(A[0]-t*C[0])
print('min denominator and min inactive slack',float(min(D)),float(min(slack)))
assert min(slack)>Q(1,10**7)
A=[r[:24] for r in J[:21]]
H=[r[:24] for r in J[21:45]]
assert H==list(map(list,zip(*H)))
K=100000
L=diff(mm(list(zip(*A)),[[2*K*p*x for x in row] for p,row in zip(mu,A)]),H)
M=diff(L,[[Q(v,10000) for v in row] for row in I(24)])
W=inv(np.linalg.cholesky(np.array(M,dtype=float)))
defect=norm(diff(I(24),mm(mm(W,M),list(zip(*W)))))
print('congruence defect',float(defect))
assert defect<Q(1,2)
# Independence of the first 20 contact gradients (the last stress is positive).
S=mm(A[:20],list(zip(*A[:20])))
T=inv(S)
e=norm(diff(I(20),mm(T,S)))
print('first 20 Gram inverse norm, defect',float(norm(T)),float(e))
assert norm(T)<10**13 and e<Q(1,4)
print("PASS exact inequalities. See proof.md for the analytic estimates and theorem.")
