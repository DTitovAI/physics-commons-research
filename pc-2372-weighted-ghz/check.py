"""Check all public messages of the three instances in Section 5."""
from itertools import product
import numpy as np
def close(x,y):
    assert np.allclose(x,y,rtol=1e-11,atol=1e-11)
def outer(cols):
    v=np.array([1.])
    for x in cols:v=np.kron(v,x)
    return v
def instrument(source,p,cols,perms):
    d,r=len(source),len(p)
    src=np.array(source)
    tgt=np.pad(p,(0,d-r))
    vectors=[np.pad(c,((0,0),(0,d-r))) for c in cols]
    eye=np.eye(d)
    target=sum(np.sqrt(tgt[i])*outer([eye[i]]+[c[:,i] for c in vectors]) for i in range(r))
    success=0.
    eff=np.zeros((d,d),complex)
    for v in vectors[1:]:
        ops=[v[:,:r]*np.exp(2j*np.pi*l*np.arange(r)/r)/np.sqrt(r) for l in range(r)]
        close(sum(m.conj().T @ m for m in ops),np.eye(r))
    count=0
    for (a,perm),l in product(perms,range(d)):
        phase=np.exp(2j*np.pi*l*np.arange(d)/d)
        M=vectors[0][:,perm]*(phase*np.sqrt((a/d)*tgt[perm]/src))
        eff+=M.conj().T @ M
        for steps in product(range(r),repeat=len(vectors)-1):
            tot=0.
            for i,k in enumerate(perm):
                if k>=r:continue
                turns=[np.exp(2j*np.pi*z*k/r) for z in steps]
                loc=[eye[k]/(phase[i]*np.prod(turns)), M[:,i]]
                loc.extend(t*c[:,k]/np.sqrt(r) for t,c in zip(turns,vectors[1:]))
                tot+=np.sqrt(src[i])*outer(loc)
            close(tot,target*np.sqrt(a/d/r**len(steps)))
            success+=np.vdot(tot,tot).real
            count+=1
    close(eff,np.diag(sum(a*tgt[perm]/src for a,perm in perms)))
    assert np.linalg.eigvalsh(eye-eff).min()>-1e-11
    close(success,sum(a for a,_ in perms))
    print('d,r,successful messages,total probability',d,r,count,round(success,8))
def npt(p,cols):
    r=len(p)
    state=sum(np.sqrt(p[i])*outer([np.eye(r)[i]]+[c[:,i] for c in cols]) for i in range(r))
    dims=[r]+[v.shape[0] for v in cols]
    for i in range(1,len(dims)):
        mat=np.moveaxis(state.reshape(dims),i,0).reshape(dims[i],-1)
        red=mat.T @ mat.conj()
        pt=red.reshape(r,-1,r,red.shape[0]//r).transpose(2,1,0,3).reshape(red.shape)
        assert np.linalg.eigvalsh(pt).min()<-1e-6
    print('Negative partial transpose after each required deletion.')
bits=[np.eye(2)[:,[0,0,1,1]],np.eye(2)[:,[0,1,0,1]]]
p=np.arange(4,0,-1)/10
instrument(np.full(5,.2),p,bits,[(.2,np.roll(np.arange(5),i)) for i in range(5)])
npt(p,bits)
u=np.array([[1,0,2**-.5],[0,1,2**-.5]])
cols=[u]*3
assert np.linalg.matrix_rank((u.T @ u)**2)==3
p=np.ones(3)/3
lam=np.array([.36,.33,.31])
for m in (1,2,3):
    vals=np.linalg.eigvalsh((u.T @ u)**m/3)[::-1]
    t=2**((1-m)/2)
    close(vals,np.array([1+t,1,1-t])/3)
    assert np.all(np.cumsum(vals)[:2]>np.cumsum(lam)[:2])
close(min(np.cumsum(lam[::-1])/np.cumsum(p[::-1])),.93)
instrument(lam,p,cols,[(.93,np.arange(3))])
instrument(p,p,cols,[(1.,np.arange(3))])
npt(p,cols)
close(np.kron([.5,.5],[.5,.5]),np.ones(4)/4)
print('Cut, separation and unused-factor checks passed.')
