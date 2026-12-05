"""Rigorous per-spin energy interval for the original Hamiltonian at the target."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh
from scipy.sparse.csgraph import connected_components
from quadratic import enable,expanded_atoms
from certificate import add,make,quantize
from mixed_cells import endpoints
from fusion import LocalPencil
from verify_mixed import spin_flip_blocks,check_periodic_support
from compact_gram import verify_block


def target_cell(record):
    g=F(record['rational_certificate']['g']);G=F(63,100)
    weights=[w*(G/g if op[0]=='p' else 1) for w,op in zip(quantize(record,g),record['operators'])]
    # Round on a common grid, then impose the exact physical orbit totals.
    grid=100000000
    rounded=[round(w*grid) for w in weights]
    for kind,total in [('q',1),('p',2*G),('v',F(9,100))]:
        ix=[i for i,k in enumerate(record['operators']) if k[0]==kind]
        if kind=='v' and any(op[0]=='w' for op in record['operators']):
            raise ValueError('This optional reduction assumes complete vertical links')
        rounded[max(ix,key=lambda j:abs(rounded[j]))]+=int(total*grid)-sum(rounded[j] for j in ix)
    r={k:record[k] for k in ('points','extra','operators')}
    r['rational_certificate']=dict(g=str(G),denominator=grid,numerators=rounded)
    return r


def run(record,epsilon=None):
    G=F(63,100)
    assert F(record['rational_certificate']['g'])==G
    poly={}
    for c,p in zip(quantize(record,G),expanded_atoms(record['points'],record['extra'],record['operators'])):
        for w,v in p.items():add(poly,w,c*v)
    op=LocalPencil(poly,{})
    cert=make(record,G) if epsilon is not None else None
    worst=1.;blocks=[];central=0
    for mask in range(1<<len(op.passive)):
        state,(m,_)=op.matrices(mask)
        if not len(state):continue
        central+=len(state)
        _,zeros=op.states(mask)
        scale=1+zeros.astype(np.int64)%2
        if epsilon is None:
            d=sparse.diags(1/np.sqrt(scale))
            a=d@(m.astype(float)/op.den[0])@d
            if len(state)<35:
                v=eigh(a.toarray(),subset_by_index=[0,0],eigvals_only=True)[0]
            else:
                v=eigsh(a,which='SA',k=1,v0=np.random.default_rng(mask+151).standard_normal(len(state)),
                      tol=4e-7,return_eigenvectors=False)[0]
            worst=min(worst,v)
            print('mask',mask,'size',len(state),'least candidate',v,'running',worst,flush=True)
        else:
            addition=epsilon*op.den[0]
            assert int(abs(m.data).max())*addition.denominator+2*abs(addition.numerator)<2**61
            lifted=m*addition.denominator+sparse.diags(scale*addition.numerator,format='csr',dtype=np.int64)
            mats=spin_flip_blocks(lifted,state,record) if op.n%2==0 else [lifted]
            for mat in mats:
                co,labels=connected_components(mat,directed=False)
                for k in range(co):
                    ids=np.flatnonzero(labels==k)
                    test=verify_block(mat[ids,:][:,ids],verbose=False)
                    assert test['margin']>0
                    blocks.append(test)
            print('positive shifted sector',mask,'complete',flush=True)
    if epsilon is None:return float(worst)
    from math import comb
    vacuum=comb(len(record['extra']),len(record['extra'])//2)
    assert central+vacuum==comb(op.n,op.n//2)
    return dict(g=str(G),h='9/100',local_shift=str(epsilon),central_dimension=central,
          shifted_matrix_denominator=op.den[0]*(epsilon*op.den[0]).denominator,periodic_support=check_periodic_support(cert),blocks=blocks,
          dimer_energy_per_spin='-3/8',ground_energy_per_spin_lower=str(-F(3,8)-epsilon/2),
          potential_lowering_per_spin_at_most=str(epsilon/2))


if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('record',type=Path);a.add_argument('--shift',type=F)
    a.add_argument('--save',type=Path);a.add_argument('--produce',type=Path)
    z=a.parse_args();enable();r=json.loads(z.record.read_text())
    if F(r['rational_certificate']['g'])!=F(63,100):r=target_cell(r)
    if z.produce:z.produce.write_text(json.dumps(r,indent=2)+'\n')
    result=run(r,z.shift)
    if z.save:z.save.write_text(json.dumps(result,indent=2)+'\n')
    print('result',result if z.shift is None else result['ground_energy_per_spin_lower'],flush=True)
