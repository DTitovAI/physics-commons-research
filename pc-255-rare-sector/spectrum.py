"""Numerical diagnostic. Assemble every tree in the structural subspace separately."""
import numpy as np
from check import vertices,forward,penalized
from math import sqrt

def multiplicity(v):
    x,y,h,j=v
    bad_return=h[0]=='l' and (j==len(x) or x[j] not in ('-',h[1]))
    extra=bad_return and j==0 and y[0]!='-'
    return int(penalized(v))+int(extra)

def run(m):
    M=2*m+2
    gamma=0.25  # KL = 16, before the overall rescaling of interactions
    e=gamma/M
    def weight(v):
        x,y,h,j=v
        if h=='r' and j==m: return 1.
        if h=='C' and x[0]!='-' and y[0]!='-': return gamma
        return e
    V=list(vertices(m))
    nonroots={w for v in V for w in forward(v)}
    small=[]
    counted=0
    for u in V:
        if u in nonroots: continue
        tree=[u]
        for v in tree: tree.extend(forward(v))
        counted+=len(tree)
        ids={t:i for i,t in enumerate(tree)}
        A=np.diag([float(multiplicity(v)) for v in tree])
        for v in tree:
            i=ids[v]
            ws=forward(v)
            for w in ws:
                j=ids[w]
                r=weight(w)/(sqrt(len(ws))*weight(v))
                a=1/(1+r*r)
                A[i,i]+=r*r*a
                A[j,j]+=a
                A[j,i]=A[i,j]=-r*a
        spectrum=np.linalg.eigvalsh(A)
        small.extend(spectrum[:2])
    assert counted==len(V)
    small.sort()
    H=2*M*M
    assert abs(small[0])<1e-11 and small[1]>=e*e/(36*H)
    if m>=2:
        t=m+1+sum(4*n+3 for n in range(1,m))
        assert small[1]<=e*e/t+1e-12
    print('m',m,'dimension',counted,'zero modes 1','gap %.5g'%small[1],
          'gap times 16 M^4 %.4g'%(small[1]*16*M**4))

if __name__=='__main__':
    for m in range(1,5):run(m)
