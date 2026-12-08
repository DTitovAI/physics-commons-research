"""Independent dense entropy test for PC-1406, including hidden switches. Requires NumPy."""
from itertools import product
import numpy as np

def labels(n):return np.array(list(product((0,1),repeat=n)),int)
def kron(arr):
    a=np.ones((1,1))
    for t in arr:a=np.kron(a,t)
    return a

# Four squares, three X checks (one redundant), one Z check, four
# switches and four correlated bits. Parameters here keep all probabilities
# well-conditioned, rather than model the low-temperature limit.
X=np.array([[0,1],[1,0]])
Z=np.diag([1,-1])
I=np.eye(2)
support=[(0,1),(2,3),(0,1,2,3),(0,1,2,3)]
ops=[kron([M if j in sites else I for j in range(4)]) for M,sites in zip([X,X,X,Z],support)]
assert all(np.allclose(a@b,b@a) for a,b in product(ops,repeat=2))
fl=labels(8); sq=labels(4)
sigma=np.tile(np.eye(16),(len(fl),1,1))
models=[np.ones((len(fl),16)),np.ones((len(fl),16))]
for j,(sites,S) in enumerate(zip(support,ops)):
    switch=fl[:,2*j]
    leaf=fl[:,2*j+1]
    base=np.where(switch==1,np.where(leaf,1.,3.),8.)
    t=.73*switch
    sigma=sigma@(np.eye(16)+t[:,None,None]*S)
    sigma*=base[:,None,None]
    parity=(-1.)**(sq[:,sites].sum(axis=1))
    models[int(j==3)]*=base[:,None]*(1+t[:,None]*parity)
sigma/=np.trace(sigma,axis1=1,axis2=2).sum()
for m in models:m/=m.sum()

def aggregate(v,bits,sel):
    idx=bits[:,sel]@(2**np.arange(len(sel)))
    o=np.zeros((2**len(sel),)+v.shape[1:])
    np.add.at(o,idx,v)
    return o
def H(x):
    assert x.min()>0 and abs(x.sum()-1)<1e-10
    return -np.sum(x*np.log(x))
def tr_data(v,sites):
    b=v.reshape((len(v),)+(2,)*8)
    n=4
    for j in reversed(range(4)):
        if j not in sites:
            b=np.trace(b,axis1=1+j,axis2=1+j+n);n-=1
    return b.reshape(len(v),2**n,2**n)
def subset(mask,n):return [i for i in range(n) if mask>>i&1]

count=0;worst=0
for ds in range(16):
    sites=subset(ds,4)
    blocks=tr_data(sigma,sites)
    lookup={}
    for ty,inds in enumerate([range(6),range(6,8)]):
        m=aggregate(models[ty].T,sq,sites).T
        for msk in range(2**len(inds)):
            sel=[inds[i] for i in subset(msk,len(inds))]
            lookup[ty,msk]=H(aggregate(m,fl,sel))
    for mask in range(256):
        v=aggregate(blocks,fl,subset(mask,8))
        actual=H(np.linalg.eigvalsh(v))
        predicted=lookup[0,mask%64]+lookup[1,mask>>6]-len(sites)*np.log(2)
        err=abs(actual-predicted)
        worst=max(err,worst)
        assert err<1e-10
        count+=1
print('Partial trace vs. two classical entropies:',count,'subsystems. Maximum error',format(worst,'.3g'),'nats')
