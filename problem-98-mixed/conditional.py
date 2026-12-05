"""Search for positive cells with three-dimer terms cancelling in the lattice sum."""
import argparse
import json
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy import sparse

from certificate import group, transform
from fast_search import optimize
from gauges import extend
from mixed_cells import Mixed, shapes


def signature(blocks, interchangeable):
    """Space-group orbit modulo even translations, with marked roles preserved."""
    images=[]
    for symmetry in group():
        coords=[sorted(transform(s,symmetry) for s in block) for block in blocks]
        origin=tuple(x-x%2 for x in min(s for block in coords for s in block))
        normalized=[tuple(tuple(x-y for x,y in zip(s,origin)) for s in block) for block in coords]
        if interchangeable:
            normalized.sort()
        images.append(tuple(normalized))
    return min(images)


def add_conditionals(cell):
    groups=defaultdict(list)
    parts=cell.parts[:]
    for index,op in enumerate(cell.names):
        if op[0] not in ('p','v','w'):
            continue
        i,j,side=op[1:]
        second=cell.sitegroups[j] if side in (2,3) else (cell.sitegroups[j][side],)
        for k,marker in enumerate(cell.sitegroups[:cell.n]):
            if k in (i,j):
                continue
            blocks=[marker,cell.sitegroups[i],second]
            key=('bond',signature(blocks,False))
            groups[key].append(((k,i,j,side),index))
    for k,i,j in combinations(range(cell.n),3):
        blocks=[cell.sitegroups[t] for t in (k,i,j)]
        key=('occupation',signature(blocks,True))
        groups[key].append(((k,i,j,-1),None))
    def mat(record):
        (k,i,j,_),index=record
        if index is None:
            return sparse.diags((cell.qs[k]&cell.qs[i]&cell.qs[j]).astype(float),format='csr')
        return parts[index].multiply(cell.qs[k][:,None]).tocsr()
    for records in groups.values():
        if len(records)<2:
            continue
        first=mat(records[0])
        for record in records[1:]:
            diff=mat(record)-first
            if diff.nnz:
                cell.add(['conditional',*record[0],*records[0][0]],'gauge',diff)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('shape')
    parser.add_argument('seed',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--steps',type=int,default=100)
    parser.add_argument('--target',type=float,default=0.5959)
    args=parser.parse_args()
    initial=json.loads(args.seed.read_text())
    points,tips=shapes()[args.shape]
    cell=extend(Mixed(points,tips),2)
    add_conditionals(cell)
    count=sum(op[0]=='conditional' for op in cell.names)
    print(args.shape,'new independent-search coordinates',count,flush=True)
    log=args.output.with_suffix('.log')
    result=optimize(cell,initial,args.steps,log,args.target)
    args.output.write_text(json.dumps(result)+'\n')
    print(args.shape,result['iterations'],result['lower'],result['upper'],flush=True)
