"""Lift a previous physically embedded positive cell into a richer geometry."""
from fractions import Fraction as F
from math import floor,lcm
import numpy as np
from scipy import sparse
from geometry import PREVIOUS
from certificate import quantize,add
from freeze import freeze
from fusion import LocalPencil
from quadratic import expanded_atoms


def terms(record,weights):
    result={}
    for c,op in zip(weights,expanded_atoms(record['points'],record['extra'],record['operators'])):
        for word,v in op.items():
            add(result,word,c*v)
    return result


def physical_matrix(poly,cell):
    kernel=LocalPencil(poly,{},declared_groups=cell.sitegroups)
    cell.active_dimers.update(kernel.active)
    rows=[];cols=[];values=[]
    for mask in range(1<<len(kernel.passive)):
        state,(mat,_)=kernel.matrices(mask)
        if not len(state):
            continue
        _,zeros=kernel.states(mask)
        norm=np.sqrt(1.+(zeros%2).astype(float))
        coo=mat.tocoo()
        pos=cell.lookup[state]
        assert np.all(pos>=0)
        rows.append(pos[coo.row]);cols.append(pos[coo.col])
        values.append((coo.data/kernel.den[0])/(norm[coo.row]*norm[coo.col]))
    return sparse.csr_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),
                             shape=(cell.dim,cell.dim))


def inject(cell,source):
    # Uniform positive physical coefficients give the same translated sum as the
    # original certificate. Their difference is one exact, zero-sum coordinate.
    g=F(floor(float(source['lower'])*1000000),1000000)
    frozen=freeze(source,g)
    old=terms(frozen,quantize(frozen,g))
    roles=np.asarray(cell.orbits)
    fields={k:list(np.flatnonzero(roles==k)) for k in ('q','p','v','w')}
    new_weights=[F(0) for _ in roles]
    for k,total in [('q',F(1)),('p',2*g),('v',F(9,100))]:
        if k=='v' and not fields[k]:
            k='w';total*=2
        for i in fields[k]:
            new_weights[i]=total/len(fields[k])
    ref=dict(points=cell.points,extra=cell.extra,operators=cell.names)
    simple=terms(ref,new_weights)
    for word,val in simple.items():
        add(old,word,-val)
    scale=F(1,16)
    old={k:v/scale for k,v in old.items()}
    den=lcm(*(v.denominator for v in old.values()))
    raw=[[int(v*den),[list(t) for t in w]] for w,v in sorted(old.items())]
    new_weights.append(scale)
    cell.add(['physical_gauge',den,raw],'gauge',physical_matrix(old,cell))
    return np.array(list(map(float,new_weights)))
