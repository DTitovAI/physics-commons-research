"""Exact local positivity in conserved occupation and spin-flip sectors."""
from math import comb
import numpy as np
from scipy.sparse.csgraph import connected_components
from quadratic import expanded_atoms
from fusion import LocalPencil
from certificate import add,make,quantize
from mixed_cells import endpoints
from verify_mixed import check_periodic_support,spin_flip_blocks
from compact_gram import verify_block


def sector_proof(record,g):
    certificate=make(record,g)
    poly={}
    for w,op in zip(quantize(record,g),expanded_atoms(record['points'],record['extra'],record['operators'])):
        for term,v in op.items():
            add(poly,term,w*v)
    operator=LocalPencil(poly,{})
    assert {tuple(sorted(endpoints(c))) for c in record['points']}==set(operator.groups[:operator.f])
    assert set(map(tuple,record['extra']))=={group[0] for group in operator.groups[operator.f:]}
    assert operator.n<31
    even=operator.n%2==0
    blocks=[];sizes=[0,0];central=0
    for mask in range(1<<len(operator.passive)):
        states,(matrix,_)=operator.matrices(mask)
        if not len(states):
            continue
        central+=len(states)
        sectors=spin_flip_blocks(matrix,states,record) if even else [matrix]
        for sector,mat in enumerate(sectors):
            sizes[sector]+=mat.shape[0]
            if mat.shape[0]==0:
                continue
            count,labels=connected_components(mat,directed=False)
            for i in range(count):
                indices=np.flatnonzero(labels==i)
                block=verify_block(mat[indices,:][:,indices])
                assert block['margin']>0
                blocks.append(block)
            print('verified sector',mask,sector,mat.shape[0],flush=True)
    vacuum=comb(len(record['extra']),len(record['extra'])//2)
    assert central+vacuum==comb(operator.n,operator.n//2)
    return dict(g=str(g),h='9/100',denominator=operator.den[0],central_dimension=central,
                translated_terms=len(certificate['terms']),periodic_support=check_periodic_support(certificate),
                spin_flip_sector_sizes=sizes if even else [],blocks=blocks)
