"""Convert an inherited certificate back to primitive interactions before rational rounding."""
from collections import defaultdict
from fractions import Fraction as F
import argparse,json
from pathlib import Path

from geometry import PREVIOUS
from certificate import quantize
from freeze import freeze
from mixed_cells import endpoints
from quadratic import expanded_atoms
from bootstrap import terms


def remap(record,target,desc):
    old=[endpoints(c) for c in record['points']]+[(tuple(s),) for s in record['extra']]
    new=[endpoints(c) for c in target['points']]+[(tuple(s),) for s in target['extra']]
    owner={s:(i,j) for i,sites in enumerate(new) for j,s in enumerate(sites)}
    def idx(i):
        group,side=owner[old[i][0]]
        if len(old[i])==2:
            assert tuple(new[group])==tuple(old[i])
        return group
    def bond(args):
        i,j,side=args
        if len(old[j])==1 and len(new[idx(j)])==2:
            assert side==3
            side=owner[old[j][0]][1]
        return [idx(i),idx(j),side]
    name,*v=desc
    if name=='q': return [name,idx(v[0])]
    if name in ('v','w','p'):return [name,*bond(v)]
    if name in ('qq','tt','tt2'):return [name,*map(idx,v)]
    if name=='hop':return [name,[[w,idx(i),idx(j)] for w,i,j in v[0]]]
    if name=='jordan':return [name,*[bond(b) for b in v]]
    if name=='markers':return [name,*[[idx(s[0]),idx(s[1]),*bond(s[2:])] for s in v]]
    if name=='conditional':
        a=[]
        for k,i,j,side in (v[:4],v[4:]):
            a.extend([idx(k),idx(i),idx(j),-1] if side==-1 else [idx(k),*bond((i,j,side))])
        return [name,*a]
    if name=='sum':
        entries=[]
        for w,(_,i,j,side) in v[0]:
            ii,jj,ss=bond((i,j,side))
            if ss in (0,1):
                entries.extend([[str(F(w)/2),['x',ii,jj,2]],[str(F(w)*(1 if ss==0 else -1)/2),['x',ii,jj,4]]])
            else:
                entries.append([w,['x',ii,jj,ss]])
        return ['sum',entries]
    raise ValueError(name)


def flatten(record,source,origin=None):
    beta=F(1,16)
    inherited,= [i for i,d in enumerate(record['operators']) if d[0]=='physical_gauge']
    _,den,raw=record['operators'][inherited]
    gauge={tuple(map(tuple,w)):F(v,den) for v,w in raw}
    from math import floor
    g=F(floor(source['lower']*1000000),1000000) if origin is None else origin
    old=freeze(source,g)
    old_w=quantize(old,g)
    names=[d for i,d in enumerate(record['operators']) if i!=inherited]
    weight=[w for i,w in enumerate(record['weights']) if i!=inherited]
    cols=defaultdict(list)
    for i,d in enumerate(names):
        cols[d[0]].append(i)
    simple=[F(0) for _ in names]
    for k,total in [('q',1),('p',2*g),('v',F(9,100))]:
        if k=='v' and not cols[k]:
            k='w';total*=2
        for i in cols[k]:simple[i]=F(total)/len(cols[k])
    amplitude=record['weights'][inherited]/float(beta)
    weight=[w-amplitude*float(s) for w,s in zip(weight,simple)]
    newops=[remap(source,record,d) for d in old['operators']]
    simplepoly=terms(dict(points=record['points'],extra=record['extra'],operators=names),simple)
    if origin is not None:
        # One exact alternate coefficient representation of the embedded polynomial.
        from recover import solve_weights
        desired={k:beta*gauge.get(k,0)+simplepoly.get(k,0) for k in set(gauge)|set(simplepoly)}
        desired={k:v for k,v in desired.items() if v}
        old_w=solve_weights(old,old_w,desired,g)
    oldpoly=terms(old,old_w)
    rep=dict(points=record['points'],extra=record['extra'],operators=newops)
    assert terms(rep,old_w)==oldpoly,'Changed primitive in physical coordinates'
    simplepoly=terms(dict(rep,operators=names),simple)
    assert all(beta*gauge.get(k,0)==oldpoly.get(k,0)-simplepoly.get(k,0) for k in set(gauge)|set(oldpoly)|set(simplepoly)),'Wrong source or geometry for this inherited operator'
    where={json.dumps(k):i for i,k in enumerate(names)}
    for d,v in zip(newops,old_w):
        key=json.dumps(d)
        if key in where:
            weight[where[key]]+=amplitude*float(v)
        else:
            where[key]=len(names);names.append(d);weight.append(amplitude*float(v))
    return dict(points=record['points'],extra=record['extra'],operators=names,weights=weight,lower=record['lower'])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('record',type=Path);p.add_argument('ancestor',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--origin',type=F)
    a=p.parse_args();d=flatten(json.loads(a.record.read_text()),json.loads(a.ancestor.read_text()),a.origin)
    a.out.write_text(json.dumps(d)+'\n')
    print('exact physical embedding verified',len(d['operators']),'operators',flush=True)
