"""Open ferromagnets in a physical Pauli basis and AKLT densities on explicit rings."""
from itertools import product
from pathlib import Path
import json
from flint import fmpz_mat
import numpy as np


def pauli_action(words,n):
    # One row per output word and unnormalized symmetric Dicke input.
    rows=[[0]*len(words) for _ in range((n+1)*2**n)]
    for col,(a,b) in enumerate(words):
        for y in range(2**n):
            x=y^a
            rows[x.bit_count()*2**n+y][col]=(-1)**((b&x).bit_count())
    return fmpz_mat(rows)


def open_ferromagnet(r,n):
    dimension=0
    for parity in (0,1):
        local=[(a,b) for a,b in product(range(2**r),repeat=2) if (a&b).bit_count()%2==parity]
        translations=[[(a<<j,b<<j) for a,b in local] for j in range(n-r+1)]
        physical=sorted(set().union(*map(set,translations)))
        idx={x:i for i,x in enumerate(physical)}
        global_dim=len(physical)-pauli_action(physical,n).rank()
        null,m=pauli_action(local,r).nullspace()
        cols=[]
        for word_list in translations:
            for k in range(m):
                v=[0]*len(physical)
                for row,key in enumerate(word_list):
                    v[idx[key]]=int(null[row,k])
                cols.append(v)
        local_dim=fmpz_mat(cols).rank() if cols else 0
        dimension+=global_dim-local_dim
    assert dimension==0
    return {'sites':n,'range':r,'quotient':dimension}


def aklt_rings(n,bases):
    matrices=np.array([[[0,1],[0,0]],[[-1,0],[0,1]],[[0,0],[-2,0]]],dtype=np.int64)
    t=np.eye(2,dtype=np.int64)[None,:,:]
    for j in range(n):
        t=(t[:,None,:,:]@matrices[None,:,:,:]).reshape(-1,2,2)
    state=np.trace(t,axis1=1,axis2=2).reshape([3]*n)
    positions=np.arange(3**n).reshape([3]*n)
    actions=0
    for k in range(n//2+1):
        if not np.any(state):
            break
        flat=state.reshape(-1)
        for r in (2,3):
            mapped=[]
            for j in range(n):
                inside=[(j+l)%n for l in range(r)]
                outside=[s for s in range(n) if s not in inside]
                mapped.append(positions.transpose(inside+outside).reshape(3**r,-1))
            for h in bases[str(r)]:
                total=np.zeros_like(flat)
                sign=-1 if h['type']=='imaginary antisymmetric' else 1
                assert n*sum(abs(e[2])*2 for e in h['entries'])*int(np.max(np.abs(state)))<2**62
                for v in mapped:
                    for a,b,w in h['entries']:
                        total[v[a]]+=w*flat[v[b]]
                        if a!=b:
                            total[v[b]]+=sign*w*flat[v[a]]
                assert not np.any(total)
                actions+=1
        raised=np.zeros_like(state)
        for j in range(n):
            raised.swapaxes(0,j)[0]+=(-1)**j*state.swapaxes(0,j)[2]
        assert not np.any(raised%(k+1))
        state=raised//(k+1)
    return {'length':n,'nonzero_tower_levels':actions//5,'annihilating_sums_checked':actions}


if __name__=='__main__':
    reps=json.loads((Path(__file__).parent/'representatives.json').read_text())
    print(json.dumps({'open_ferromagnets':[open_ferromagnet(r,n) for r,n in [(2,4),(2,5),(3,5),(3,6)]],
                'AKLT_basis_on_direct_rings':[aklt_rings(n,reps) for n in (8,10,12)]},indent=2))
