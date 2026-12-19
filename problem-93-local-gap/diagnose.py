"""Tangent and supporting functional diagnostic for the two active modes."""
from itertools import permutations
import numpy as np
from scipy.linalg import null_space
from math import sqrt
np.set_printoptions(precision=8,linewidth=150,suppress=True)
s=sqrt(2)
a=sqrt(6-2*sqrt(6))/6
b=sqrt(6+2*sqrt(6))/6
M=np.array([[-1/3,s/3,-2/3,-s/3],[-s/3,-1/3,s/3,-2/3],[s*b,s*a,a,-b],[s*a,-s*b,-b,-a]])
src=[(),(0,),(0,),(1,),(1,),(0,1),(0,1),(0,1)]
out=[(),(0,),(1,),(0,),(1,),(0,0),(0,1),(1,1)]
def amplitudes(N):
    return np.array([sum(np.prod([N[i,j] for i,j in zip(p,c+(2,3))]) for p in permutations(r+(2,3))) for r,c in zip(out,src)])
def deriv(N):
    m=N.shape[0]
    I=np.eye(m*m).reshape(m*m,m,m)
    jac=np.array([amplitudes(N+1j*1e-15*(N@e)).imag*1e15 for e in I]).T
    return jac
if __name__=='__main__':
    print(M,'orth',M.T@M,'amps',amplitudes(M))
    jac=deriv(M)
    for idx in [4]:
        x=np.eye(idx)
        skew=np.array([np.outer(u,v)-np.outer(v,u) for i,u in enumerate(x) for v in x[i+1:]])
        sym=np.array([(np.outer(u,v)+np.outer(v,u))/(1+int(i==j)) for i,u in enumerate(x) for j,v in enumerate(x) if j>=i])
        T=jac@skew.reshape(len(skew),-1).T
        S=jac@sym.reshape(len(sym),-1).T
        tar=[1,1,0,0,1,0,-1,0]
        E=np.vstack([T.T,tar])
        rhs=np.eye(7)[-1]
        sol=np.linalg.lstsq(E,rhs,rcond=1e-10)[0]
        print('ranks',np.linalg.matrix_rank(T),np.linalg.matrix_rank(S),'res',np.linalg.norm(E@sol-rhs),'sol',sol,null_space(E))
        print('tangent real',null_space(T).T,'imag',null_space(S).T)
        print('G0',(sol@jac).reshape(idx,idx),'evals',np.linalg.eigvalsh((sol@jac).reshape(idx,idx)))
        for u in null_space(E).T: print('G1',(u@jac).reshape(idx,idx))
