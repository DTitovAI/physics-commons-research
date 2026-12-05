"""Independent Pauli-word vacuum test and direct local matrix-entry comparisons."""
import argparse,json
from fractions import Fraction as F
from itertools import product
from math import lcm
from pathlib import Path
import numpy as np

from quadratic import expanded_atoms,enable
from certificate import quantize,add
from fusion import LocalPencil


def check(record):
    g=F(record['rational_certificate']['g'])
    poly={}
    for c,atoms in zip(quantize(record,g),expanded_atoms(record['points'],record['extra'],record['operators'])):
        for w,v in atoms.items():add(poly,w,c*v)
    op=LocalPencil(poly,{})
    sites=[p for block in op.groups for p in block]
    weights=[];codes=[];physical=[]
    den=lcm(*(x.denominator for x in poly.values()))
    idx={q:j for j,q in enumerate(sites)}
    axis={'X':1,'Y':2,'Z':3}
    u=np.array([[0,1,0,0],[1,0,1,0],[-1,0,1,0],[0,0,0,1]],dtype=np.int64)
    z=np.diag([1,-1]);x=np.array([[0,1],[1,0]]);y=np.array([[0,-1],[1,0]])
    one=np.eye(2,dtype=np.int64)
    factors=[one,x,y,z]
    tables=[]
    for block in op.groups:
        m=u if len(block)==2 else one
        full=[np.kron(a,b) for a,b in product(factors,repeat=2)] if len(block)==2 else factors
        tables.append(np.asarray([m.T@a@m for a in full]))
    for word,value in poly.items():
        axes={t[:3]:axis[t[3]] for t in word}
        bygroup=[[axes.get(p,0) for p in block] for block in op.groups]
        codes.append([4*row[0]+row[1] if len(row)==2 else row[0] for row in bygroup])
        ys=sum(p[3]=='Y' for p in word);assert ys%2==0
        coeff=int(value*den)*(-1)**(ys//2)
        weights.append(coeff)
        flip=sum(1<<(op.n-1-idx[s]) for s,t in axes.items() if t in (1,2))
        sign=sum(1<<(op.n-1-idx[s]) for s,t in axes.items() if t in (2,3))
        physical.append((flip,sign,coeff))
    assert sum(map(abs,weights))*(1<<op.f)<2**62
    weights=np.array(weights,dtype=np.int64);codes=np.asarray(codes,dtype=np.int16)
    parity=np.zeros(1<<op.n,dtype=np.int8)
    # The two halves at each step have opposite population parity.
    for bit in range(op.n): parity[1<<bit:1<<(bit+1)]=1-parity[:1<<bit]
    singles=op.n-2*op.f
    for edge in range(1<<singles):
        states=np.array([0],dtype=np.int32);signs=np.ones(1,dtype=np.int64)
        for j in range(op.f):
            states=np.concatenate((4*states+1,4*states+2))
            signs=np.concatenate((signs,-signs))
        states=(states<<singles)+edge
        response=np.zeros(1<<op.n,dtype=np.int64)
        for flip,sgn,c in physical:
            response[states^flip]+=c*signs*(1-2*parity[states&sgn])
        assert np.count_nonzero(response)==0,'Physical vacuum columns'
    rng=np.random.default_rng(984)
    checked=0
    masks=sorted(set([0,1,(1<<len(op.passive))-1]))
    for mask in masks:
        state,(mat,_)=op.matrices(mask)
        for _ in range(30):
            i=int(rng.integers(len(state)))
            candidates=mat.indices[mat.indptr[i]:mat.indptr[i+1]]
            for j in [i,int(rng.choice(candidates)) if len(candidates) else i,int(rng.integers(len(state)))]:
                amp=np.ones(len(weights),dtype=np.int64);zr=zc=0
                for k,(offset,radius,table) in enumerate(zip(op.offset,op.radii,tables)):
                    a=(int(state[i])>>offset)&(radius-1);b=(int(state[j])>>offset)&(radius-1)
                    amp*=table[codes[:,k],a,b]
                    if k<op.f:zr+=int(a in (0,2));zc+=int(b in (0,2))
                expected=int(weights@amp)
                assert expected*op.den[0]==int(mat[i,j])*den*(1<<((zr//2)+(zc//2)))
                checked+=1
    return dict(g=str(g),spins=op.n,physical_vacuum_columns_annihilated=1<<singles,
                direct_integer_entries_checked=checked,distinct_Pauli_words=len(poly))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cell',type=Path)
    a=p.parse_args();enable()
    print(json.dumps(check(json.loads(a.cell.read_text())),indent=2))
