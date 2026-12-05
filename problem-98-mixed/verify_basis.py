"""Check dimer-basis reconstruction against a full ten-spin Pauli matrix."""
from fractions import Fraction as F
from itertools import product
from math import lcm
from pathlib import Path
import numpy as np
from scipy import sparse
from build_symmetric import record
from mixed_cells import endpoints
from verify_mixed import exact_matrix,seed


def verify(data=None,g=None):
    if data is None:
        data,g=record()
    poly=seed(data,g)
    groups=[endpoints(p) for p in data['points']]+[(s,) for s in map(tuple,data['extra'])]
    spins=[s for p in groups for s in p]
    n=len(spins)
    den=lcm(*(v.denominator for v in poly.values()))
    x=np.array([[0,1],[1,0]],dtype=complex);z=np.diag([1,-1])
    y=np.array([[0,-1j],[1j,0]]);identity=sparse.eye(2,format='csr')
    paulis={'X':x,'Y':y,'Z':z}
    full=sparse.csr_matrix((2**n,2**n),dtype=np.int64)
    for word,val in poly.items():
        local={site[:3]:site[3] for site in word}
        op=sparse.csr_matrix([[1.]])
        for site in spins:
            op=sparse.kron(op,paulis[local[site]] if site in local else identity,format='csr')
        assert np.all(op.data.imag==0) and np.all(op.data.real==op.data.real.astype(np.int64))
        full+=int(den*val)*op.real.astype(np.int64)
    m,scaled_den=exact_matrix(data,g)
    scale=scaled_den//den
    assert scale*den==scaled_den
    u=sparse.csr_matrix([[1]],dtype=np.int64)
    local=np.array([[0,1,0,0],[1,0,1,0],[-1,0,1,0],[0,0,0,1]],dtype=np.int64)
    for pair in groups:
        u=sparse.kron(u,local if len(pair)==2 else sparse.eye(2,dtype=np.int64),format='csr')
    configurations=[]
    vac=[]
    nfull=len(data['points'])
    for codes in product(*(range(2**len(p)) for p in groups)):
        mz=sum(([0,2,0,-2] if len(p)==2 else [1,-1])[c] for c,p in zip(codes,groups))
        if mz!=n%2:
            continue
        lex=0;little=0;off=0
        for c,pair in zip(codes,groups):
            lex=lex*(2**len(pair))+c
            little+=c<<off;off+=len(pair)
        if not any(codes[:nfull]):
            vac.append(lex)
            continue
        zeros=sum(c in (0,2) for c in codes[:nfull])
        configurations.append((little,lex,1<<(nfull//2-zeros//2)))
    configurations.sort()
    assert (full@u[:,vac]).nnz==0
    V=u[:,[c[1] for c in configurations]]@sparse.diags([c[2] for c in configurations],dtype=np.int64)
    exact=scale*(V.T@full@V)-(1<<(2*(nfull//2)))*m
    assert exact.nnz==0
    return len(spins),len(configurations),len(vac)


if __name__=='__main__':
    print('Full-spin versus dimer basis, all entries match:',verify())
    from conditional import add_conditionals
    from mixed_cells import Mixed
    from certificate import make
    data,g=record()
    cell=Mixed(data['points'],data['extra'])
    add_conditionals(cell)
    extra=[d for d in cell.names if d[0]=='conditional']
    assert extra
    data['operators']+=extra
    data['weights']+=[(i+1)/1000000 for i in range(len(extra))]
    make(data,g)
    print('Conditional exchanges, all entries match:',verify(data,g))
