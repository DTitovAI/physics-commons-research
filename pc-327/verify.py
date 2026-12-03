"""Direct local-charge algebra and finite-graph checks. Requires NumPy and SciPy."""
from itertools import combinations
import json
import numpy as np
from scipy.linalg import expm
from scipy.special import ive

I = np.eye(2, dtype=complex)
X = np.array([[0,1],[1,0]], dtype=complex)
Y = np.array([[0,-1j],[1j,0]], dtype=complex)
Z = np.diag([1.,-1.])
IA = np.eye(4, dtype=complex)
SP = (X+1j*Y)/2
SM = SP.conj().T


def algebra_basis(charges):
    seeds = [np.kron(q,IA)+np.kron(IA,q) for q in charges]
    basis = [np.eye(16,dtype=complex)/4]
    for b in basis:
        for q in seeds:
            v = q@b
            for _ in range(2):
                for a in basis:
                    v -= np.vdot(a,v)*a
            norm = np.linalg.norm(v)
            if norm > 1e-9:
                basis.append(v/norm)
    return np.asarray(basis)


def project_edge(op, basis, i, j, size):
    others = [k for k in range(size) if k not in (i,j)]
    order = [i,j]+others
    axes = order+[size+k for k in order]
    d = 4**(size-2)
    block = op.reshape([4]*(2*size)).transpose(axes).reshape(16,d,16,d).transpose(0,2,1,3)
    B = basis.reshape(len(basis),256)
    flat = block.reshape(256,d*d)
    out = (B.T @ (B.conj() @ flat)).reshape(16,16,d,d).transpose(0,2,1,3)
    return out.reshape([4]*(2*size)).transpose(np.argsort(axes)).reshape(op.shape)


def embed(mapping, size):
    op = np.array([[1]],dtype=complex)
    for i in range(size):
        op = np.kron(op,mapping.get(i,IA))
    return op


def current(i,j,size,swapped):
    op = np.zeros((4**size,4**size),dtype=complex)
    for b in ((I,X,Y,Z) if swapped else (I,)):
        pos = embed({i:np.kron(SP,b), j:np.kron(SM,b)},size)
        op += 1j*(pos-pos.conj().T)
    return op/2 if swapped else op


def spin_graph_check():
    size=3
    rates={(0,1):1.,(1,2):.65,(0,2):1.4}
    nonabelian=algebra_basis([np.kron(s,I) for s in (X,Y,Z)])
    abelian=algebra_basis([np.kron(Z,I),np.kron(I,Z),np.kron(Z,Z)])
    assert len(nonabelian)==len(abelian)==10
    def gen(op,basis):
        return sum(r*(project_edge(op,basis,i,j,size)-op) for (i,j),r in rates.items())
    L=np.zeros((size,size))
    for (i,j),r in rates.items():
        L[i,j]=L[j,i]=r/2; L[i,i]-=r/2; L[j,j]-=r/2
    errors=[]
    def compare(a,b):
        errors.append(np.linalg.norm(a-b)/max(1.,np.linalg.norm(b)))
    for i in range(size):
        for b in [abelian,nonabelian]:
            diag=embed({i:np.kron(Z,I)},size)
            predict=sum(L[k,i]*embed({k:np.kron(Z,I)},size) for k in range(size))
            compare(gen(diag,b),predict)
        tag=embed({i:np.kron(I,Z)},size)
        compare(gen(tag,nonabelian),2*L[i,i]*tag)
        compare(gen(tag,abelian),sum(L[k,i]*embed({k:np.kron(I,Z)},size) for k in range(size)))
    for i,j in combinations(range(size),2):
        hazard=sum(r for edge,r in rates.items() if i in edge or j in edge)
        bare=current(i,j,size,False)
        tagged=current(i,j,size,True)
        pred=sum(L[k,i]*current(k,j,size,False) for k in range(size) if k!=j)
        pred+=sum(L[k,j]*current(i,k,size,False) for k in range(size) if k!=i)
        compare(gen(bare,nonabelian),pred)
        compare(gen(tagged-bare/2,nonabelian),-hazard*(tagged-bare/2))
        compare(gen(tagged,abelian),-hazard*tagged)
        for charge in [np.kron(Z,I),np.kron(I,Z),np.kron(Z,Z)]:
            total=sum(embed({k:charge},size) for k in range(size))
            compare(tagged@total-total@tagged,0*tagged)
    assert max(errors)<2e-12
    return len(errors),float(max(errors))


def exterior_check():
    n=7
    edges=[(i,(i+1)%n,1.+i/9) for i in range(n)]+[(0,3,.42),(1,4,.91)]
    pairs=list(combinations(range(n),2))
    G=np.zeros((n,n)); W=np.zeros((len(pairs),len(pairs)))
    for i,j,r in edges:
        s=list(range(n));s[i],s[j]=j,i
        for a in range(n):
            G[s[a],a]+=r/2;G[a,a]-=r/2
        for k,(a,b) in enumerate(pairs):
            u,v=s[a],s[b];idx=pairs.index(tuple(sorted((u,v))))
            W[idx,k]+=(1 if u<v else -1)*r/2;W[k,k]-=r/2
    err=0.
    for t in (.03, .8, 3.7):
        k=expm(t*G)
        minors=np.array([[k[i,a]*k[j,b]-k[i,b]*k[j,a] for a,b in pairs] for i,j in pairs])
        err=max(err,float(np.max(abs(minors-expm(t*W)))))
    assert err<2e-13
    return err


if __name__=="__main__":
    count,err=spin_graph_check()
    rows=[]
    for t in (1.,10.,100.,1000.):
        k0,k1=ive(0,t),ive(1,t)
        rows.append({"t":t,"spin_density_either":k0,"spectator_dipole_commuting":k0-k1,
                     "spectator_dipole_SU2":np.exp(-2*t),"exchange_current_commuting":np.exp(-3*t),
                     "exchange_current_SU2":(k0*k0-k1*k1)/4+3*np.exp(-3*t)/4})
    print(json.dumps({"direct_charge_algebra_checks":count,"max_normalized_error":err,
                      "weighted_graph_minor_error":exterior_check(),"infinite_chain":rows},indent=2))
