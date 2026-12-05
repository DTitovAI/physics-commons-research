"""Convert exact local margins into a volume-independent spectral gap."""
import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

from certificate import group,transform
from mixed_cells import endpoints


def gap(cell,proof):
    g=F(proof['g'])
    assert F(cell['rational_certificate']['g'])==g and proof['h']=='9/100'
    assert sum(b['n'] for b in proof['blocks'])==proof['central_dimension']
    # Certify uniform coverage of every dimer type in an eight-site period.
    counts=defaultdict(F)
    syms=group()
    for sym in syms:
        for point in cell['points']:
            images=[transform(s,sym) for s in endpoints(point)]
            anchor=tuple(min(coords)%2 for coords in zip(*images))
            counts[anchor]+=F(4,len(syms)*len(cell['points']))
    assert dict(counts)=={(x,x,z):F(1) for x in (0,1) for z in (0,1)}
    margins=[]
    for block in proof['blocks']:
        method=block['method']
        if method=='diagonal':
            margin=F(block['margin'])
        else:
            assert method in ('integer_gram','tiled_integer_gram')
            margin=F(block['margin'],1<<(62-block['scale_power']))
        assert margin>0
        margins.append(margin)
    # Columns of the rational dimer basis have squared norm <=2. The
    # optional signed global-flip basis gives an additional factor <=2.
    flip_norm=2 if proof.get('spin_flip_sector_sizes') else 1
    kappa=min(margins)/(2*flip_norm*proof['denominator'])
    compared=F(25710339081,43152500600)
    result=dict(g=str(g),h='9/100',endpoint_gap=str(kappa),
                dimer_type_weights={str(t):str(v) for t,v in sorted(counts.items())})
    if 0<=compared<=g:
        result['comparison_g']=str(compared)
        result['comparison_gap']=str((1-compared/g)*F(41,50)+compared/g*kappa)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('cell',type=Path)
    p.add_argument('proof',type=Path)
    args=p.parse_args()
    print(json.dumps(gap(json.loads(args.cell.read_text()),json.loads(args.proof.read_text())),indent=2))
