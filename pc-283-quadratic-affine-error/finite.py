"""Search for unrestricted finite witnesses. Feasible fractions are diagnostics only."""
from itertools import product, combinations
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, vstack, eye, kron

def run(p, Y, X):
    m=len(Y)
    r=2*p-1
    T=np.diag([np.sqrt(1-r*r),-np.sqrt(1-r*r),1])
    # All unordered pairs of deterministic response tables. Coincident
    # tables can be included as one used table paired with an unused other.
    rows=np.array(list(product([-1,1],repeat=m)),dtype=float)
    pairs=np.array(list(combinations(range(len(rows)),2)))
    # Lift to a coupling between table pairs and Alice's +/- row label.
    # Marginals are shared pair weights and per-input selected masses.
    # Avoid a dense x-by-pair-by-query expansion.
    h=len(pairs); u=len(rows); n=len(X); w=4*h
    # per input explicit edge flows, ordered pair-major, slot then outcome
    M=csr_matrix((np.ones(w),(np.repeat(np.arange(h),4),np.arange(w))),shape=(h,w))
    E=csr_matrix((np.ones(w),(np.repeat(pairs.reshape(-1)*2,2)+np.tile([0,1],2*h),np.arange(w))),shape=(2*u,w))
    signs=np.tile([-1,1],u); B=np.repeat(rows,2,axis=0)
    C=csr_matrix(np.column_stack([signs,B,signs[:,None]*B]).T)
    # use per-input table masses on distinct rows to retain sparsity
    A=vstack([hstack([M,csr_matrix((h,2*u))]),
              hstack([E,-eye(2*u)]),
              hstack([csr_matrix((1+2*m,w)),C])],format="csr")
    b=vstack([-eye(h),csr_matrix((2*u+1+2*m,h))],format="csr")
    rhs=np.concatenate([np.r_[np.zeros(h+2*u),r*x[2],r*Y[:,2],Y@T@x] for x in X])
    mat=hstack([kron(eye(n),A),vstack([b]*n),csr_matrix(-rhs[:,None])],format='csr')
    mat=vstack([mat,csr_matrix(np.r_[np.zeros(n*(w+2*u)),np.ones(h),0][None,:])],format="csr")
    z=np.zeros(mat.shape[1]); z[-1]=-1.
    sol=linprog(z,A_eq=mat,b_eq=np.r_[np.zeros(len(rhs)),1],bounds=(0,None),method="highs-ipm",options={"threads":1})
    assert sol.success,sol.message
    print("p",p,"settings",n,m,"pairs",h,"white-noise radial factor",round(-sol.fun,9),"residual %.1e"%np.max(abs(sol.eqlin.residual)))
    if -sol.fun<1-1.e-7:
        print("Requires exact dual test")
if __name__=='__main__':
    # independent axes, including the two required transverse components
    Y=np.array([[1,0,0],[0,1,0],[0,0,1],[2,-1,2],[1,2,-2]],float)
    Y/=np.linalg.norm(Y,axis=1)[:,None]
    for p in [.515,.55,.585]:
        c=2*p-1; s=np.sqrt(1-c*c)
        X=np.vstack([Y*[1,-1,1],[[s*y[0],-s*y[1],y[2]-c] for y in Y[3:]],
                     [[s*y[0],-s*y[1],y[2]+c] for y in Y[3:]],[[1,2,1],[-1,3,4]]])
        X/=np.linalg.norm(X,axis=1)[:,None]
        run(p,Y,X)
