"""Optional rediscovery of integer witnesses with NumPy and SciPy.
The two independent verifiers require only the Python standard library.
A regenerated set may differ in the separating functions and integer scales.
"""
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb
import json
import sys
import numpy as np
from scipy import sparse
from scipy.optimize import linprog

P = list(permutations(range(4)))
def representatives():
    used=set()
    for g in combinations_with_replacement(range(24),5):
        if g[0]!=0:
            return
        if g in used:
            continue
        h=[P[i] for i in g]
        if max(r.count(j) for r in zip(*h) for j in range(4))>2:
            continue
        for cols in (h,[tuple(v.index(i) for i in range(4)) for v in h]):
            for w in set(cols):
                for p in P:
                    q=[w[i] for i in p]
                    used.add(tuple(sorted(P.index(tuple(q.index(v[i]) for i in p)) for v in cols)))
        yield g

def matrix():
    W=np.array(list(product(range(4),repeat=5)))
    blocks=[]
    b=[]
    for a in range(4):
        for t in combinations(range(5),4-a):
            k=W[:,t] @ (4**np.arange(len(t)))
            mat=sparse.coo_matrix((np.ones(len(W)),(k,np.arange(len(W)))),shape=(4**len(t),len(W)))
            blocks.append(sparse.kron([[comb(i,a) for i in range(4)]],mat))
            b.extend([2*comb(3,a)]*(4**len(t)))
    return sparse.vstack(blocks,format='csc'),np.array(b)

def find(g,Q,b):
    v=np.array([[i]*5 for i in range(4)]+list(zip(*(P[j] for j in g))))
    ix=v @ (4**np.arange(5))+3072
    B=Q[:,ix].toarray()
    d=B[:,:4].sum(1)-B[:,4:].sum(1)
    gap=b-B.sum(1)
    A=Q[:,:3072].T
    z=linprog(np.ones(2*len(b)),A_ub=sparse.hstack([-A,A]),b_ub=np.zeros(3072),
              A_eq=[np.r_[d,-d],np.r_[gap,-gap]],b_eq=[0,-1],method="highs-ipm")
    if not z.success:
        raise ArithmeticError(z.message)
    x=z.x[:len(b)]-z.x[len(b):]
    for den in (1000,10000,100000,1000000,10000000):
        m=np.rint(den*x).astype(np.int64)
        # The first 256 indicators partition all words, adding a constant.
        m[:256]+=int(max(0,-(A @ m).min()))
        if gap @ m + abs(d @ m)<0 and (A @ m).min()>=0:
            return [g,{str(i):int(k) for i,k in enumerate(m) if k}]
    raise ArithmeticError('no certificate, increase the scale')

if __name__=='__main__':
    Q,b=matrix()
    out=[]
    for j,g in enumerate(representatives(),1):
        out.append(find(g,Q,b))
        print(j,g,file=sys.stderr)
    print(json.dumps(out,separators=(',',':')))
