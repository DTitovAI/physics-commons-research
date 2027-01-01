"""Two qutrits, exact integer enumeration. The Gaussian bound at the end is illustrative."""
import itertools
import math
import collections
import numpy as np

V=np.array(list(itertools.product(range(3),repeat=4)),dtype=np.int16)
Q=V[:9,2:]
def id4(A):
    return A@np.array([27,9,3,1])
def id2(A):
    return A@np.array([3,1])
prod=(V[:,:2]@V[:,2:].T-V[:,2:]@V[:,:2].T)%3
planes={tuple(np.flatnonzero((prod[i]==0)&(prod[j]==0)))
        for i,j in zip(*np.nonzero(prod))}
def perp(K):
    return tuple(np.flatnonzero(~prod[list(K)].any(axis=0)))
pairs=sorted((K,perp(K)) for K in planes if K<perp(K))
assert len(planes)==90 and len(pairs)==45
# For each plane, use its own elements as representatives of the quotient.
cosets=np.array([id4((V[list(K)][:,None,:]+V[list(perp(K))][None,:,:])%3)
                 for pair in pairs for K in pair])
assert all(sorted(W.flat)==list(range(81)) for W in cosets)
# One generator per line, to test all Pauli phases by translation of W.
shifts=np.array([id4((V+v)%3) for v in V if id4(v)<id4(-v%3)])
assert shifts.shape==(40,81)
def check(a):
    # 0 means absent. 1,2,3 mean the three successive cubic roots of unity.
    # The following array is W multiplied by 18 times the squared norm.
    W=np.zeros((len(a),81),dtype=np.int16)
    for x in Q:
        left=a[:,id2((V[:,2:]-x)%3)]
        right=a[:,id2((V[:,2:]+x)%3)]
        arg=left-right+2*(V[:,:2]@x)
        W+=((left!=0)&(right!=0))*(3*(arg%3==0)-1)
    assert np.array_equal(W.sum(axis=1),18*(a!=0).sum(axis=1))
    lines=sum(np.all(W[:,s]==W,axis=1).astype(int) for s in shifts)
    nullity=np.select([lines==4,lines==1,lines==0],[0,1,2],default=-1)
    assert min(nullity)>=0
    multiplicity=(W.min(axis=1)<0).astype(int)
    both=np.zeros(len(a),dtype=bool)
    for i in range(0,90,2):
        both|=((W[:,cosets[i:i+2]].sum(axis=-1,dtype=np.int16)<0).any(axis=2)).all(axis=1)
    multiplicity[both]=2
    assert np.array_equal(nullity,multiplicity)
    return np.bincount(nullity,minlength=3)

def rows():
    for zeros in range(9):
        for end in itertools.product(range(4),repeat=8-zeros):
            yield (0,)*zeros+(1,)+end
A=iter(rows())
counts=np.zeros(3,dtype=int)
while True:
    block=list(itertools.islice(A,768))
    if not block:break
    counts+=check(np.array(block,dtype=np.int16))
assert counts.sum()==(4**9-1)//3
print('NumPy',np.__version__)
print('planes and unordered pairs',len(planes),len(pairs))
print('rays with m = nullity = 0, 1, 2',*map(int,counts))
print('total',int(counts.sum()))
for d in [101,1009,2003,4001]:
    a=27*math.sqrt(2)/20+.2
    single=(math.exp(-(1/4-math.log(5/4))*d)
            + (d-1)/2*math.exp(-d*(math.log(2)-.5))
            + math.exp(-d/50)+(.5*math.erfc(-a/math.sqrt(2)))**d)
    Bd=math.exp(-(1-math.log(2))*d*d)+d*d*(d*d+1)*single
    print('illustrative raw B_d',d,format(Bd,'.7g'))
