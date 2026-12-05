"""Turn a weighted mixed spin cell into an exact translated Pauli certificate."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from math import lcm
from pathlib import Path
import argparse,json
import numpy as np

from mixed_cells import endpoints


def add(target,word,value):
    if value:
        target[word]=target.get(word,0)+value
        if not target[word]:
            del target[word]


def dot(left,right):
    result={}
    for a,b in product(left,right):
        assert a!=b
        for axis in 'XYZ':
            add(result,tuple(sorted(((*a,axis),(*b,axis)))),F(1,4))
    return result


def onsite(pair):
    result=dot(pair[:1],pair[1:])
    result[()]=F(3,4)
    return result


def times(a,b):
    result={}
    imaginary={}
    for wa,x in a.items():
        for wb,y in b.items():
            phase=0
            p={s[:3]:s[3] for s in wa}
            for s in wb:
                site,axis=s[:3],s[3]
                if site not in p:
                    p[site]=axis
                elif p[site]==axis:
                    del p[site]
                else:
                    old=p[site]
                    phase+=1 if old+axis in ('XY','YZ','ZX') else -1
                    p[site]=({'X','Y','Z'}-{axis,old}).pop()
            word=tuple(sorted((*s,w) for s,w in p.items()))
            add(imaginary if phase%2 else result,word,x*y*(1 if phase%4<2 else -1))
    assert not imaginary
    return result


def local_atoms(points,extra,operators):
    pairs=[endpoints(c) for c in points]+[(tuple(s),) for s in extra]
    energies=[onsite(pair) for pair in pairs if len(pair)==2]
    def pair_op(name,i,j):
        if name=='qq':
            return times(energies[i],energies[j])
        base=dot(pairs[i],pairs[j])
        return times(base,base) if name=='tt2' else base
    def marked(k,i,j,side):
        if side==-1:
            return times(energies[k],times(energies[i],energies[j]))
        target=pairs[j] if side in (2,3) else (pairs[j][side],)
        return times(energies[k],dot(pairs[i],target))
    atoms=[]
    for name,*ids in operators:
        if name=='q':
            atoms.append(energies[ids[0]])
        elif name=='sum':
            result={}
            for factor,(_,i,j,k) in ids[0]:
                if k==4:
                    for sign,site in zip((1,-1),pairs[j]):
                        for word,value in dot(pairs[i],[site]).items():
                            add(result,word,F(factor)*sign*value)
                else:
                    for word,value in dot(pairs[i],pairs[j]).items():
                        add(result,word,F(factor)*value)
            atoms.append(result)
        elif name=='conditional':
            result=marked(*ids[:4])
            for word,value in marked(*ids[4:]).items():
                add(result,word,-value)
            atoms.append(result)
        elif name in ('p','v','w'):
            i,j,k=ids
            end=pairs[j] if k in (2,3) else (pairs[j][k],)
            atoms.append(dot(pairs[i],end))
        else:
            i,j,k,l=ids
            result=pair_op(name,i,j).copy()
            for word,value in pair_op(name,k,l).items():
                add(result,word,-value)
            atoms.append(result)
    return atoms


def quantize(record,g,grid=1000000):
    names=record['operators']
    frozen=record.get('rational_certificate')
    if frozen and F(frozen['g'])==g:
        assert len(frozen['numerators'])==len(names)
        return [F(x,frozen['denominator']) for x in frozen['numerators']]
    kinds=[d[0] for d in names]
    w=np.array(record['weights'])
    qs=[i for i,k in enumerate(kinds) if k=='q']
    ps=[i for i,k in enumerate(kinds) if k=='p']
    vs=[i for i,k in enumerate(kinds) if k=='v']
    ws=[i for i,k in enumerate(kinds) if k=='w']
    base=np.zeros(len(w))
    base[qs]=.82/len(qs)
    for i in vs+ws:
        base[i]=w[i]
        base[names[i][1]]+=w[i]
        if i in vs:
            base[names[i][2]]+=w[i]
    assert abs(sum(base[qs])-1)<1e-8
    ratio=float(g)/(sum(w[ps])/2)
    # Extrapolation above one is used only for testing candidate failure.
    scaled=ratio*w+(1-ratio)*base
    grid=lcm(grid,g.denominator,100)
    v=[round(float(x)*grid) for x in scaled]
    def correct(indices,total):
        i=max(indices,key=lambda j:abs(v[j]))
        v[i]+=total-sum(v[j] for j in indices)
    correct(qs,grid)
    correct(ps,int(2*g*grid))
    rest=18*grid//100-2*sum(v[i] for i in vs)-sum(v[i] for i in ws)
    if ws:
        v[max(ws,key=lambda j:abs(v[j]))]+=rest
    else:
        v[max(vs,key=lambda j:abs(v[j]))]+=rest//2
        assert rest%2==0
    return [F(a,grid) for a in v]


def transform(site,sym):
    x,y,z=site
    swap,sx,sy,sz,dx,dy,dz=sym
    if swap:
        x,y=y,x
    return (sx*x+dx,sy*y+dy,sz*z+dz)


def dimer_at(x,y,z):
    return endpoints(((x-y)//2,(x+y)//2,z))


@lru_cache(None)
def group():
    syms=[]
    for sym in product(range(2),(-1,1),(-1,1),(-1,1),range(2),range(2),range(2)):
        for x,z in product(range(2),repeat=2):
            sites={transform(p,sym) for p in dimer_at(x,x,z)}
            a,b,c=map(min,zip(*sites))
            if (a-b)%2 or sites!=set(dimer_at(a,b,c)):
                break
        else:
            syms.append(sym)
    return syms


def norm_word(w):
    if not w:
        return ()
    x,y,z,_=min(w)
    origin=(x-x%2,y-y%2,z-z%2)
    return tuple(sorted((a-origin[0],b-origin[1],c-origin[2],s) for a,b,c,s in w))


def translated(poly,sym):
    words=[(tuple(sorted((*transform(site[:3],sym),site[3]) for site in w)),x) for w,x in poly.items()]
    points=[q for w,x in words for q in w]
    origin=tuple(v-v%2 for v in map(min,zip(*(s[:3] for s in points))))
    return tuple(sorted((tuple((a-origin[0],b-origin[1],c-origin[2],axis) for a,b,c,axis in w),v) for w,v in words))


def involutions(poly):
    sites=sorted({q[:3] for w in poly for q in w})
    ids={s:i for i,s in enumerate(sites)}
    n=len(sites)
    identity=tuple(range(n))
    signatures={tuple(sorted((ids[s[:3]],s[3]) for s in w)):v for w,v in poly.items()}
    def invariant(p):
        return all(signatures.get(tuple(sorted((p[i],axis) for i,axis in w)))==v for w,v in signatures.items())
    def mate(x,y,z):
        return (x+(1 if (y-z)%2==0 else -1),y+(1 if (x-z)%2==0 else -1),z)
    allowed={identity}
    for i,s in enumerate(sites):
        j=ids.get(mate(*s),-1)
        if j>i:
            p=list(identity);p[i],p[j]=p[j],p[i]
            if invariant(p):
                allowed.add(tuple(p))
    for sym in group():
        new=[transform(s,sym) for s in sites]
        a=list(map(min,zip(*new)));b=list(map(min,zip(*sites)))
        if any((x-y)%2 for x,y in zip(a,b)):
            continue
        new=[tuple(x-u+v for x,u,v in zip(s,a,b)) for s in new]
        if set(new)==set(sites):
            p=tuple(ids[s] for s in new)
            if all(p[p[i]]==i for i in range(n)) and invariant(p):
                allowed.add(p)
    def compose(p,q):
        return tuple(p[j] for j in q)
    best=[]
    for length in (1,2,3):
        for choice in combinations(sorted(allowed-{identity}),length):
            if any(compose(p,q)!=compose(q,p) for p,q in combinations(choice,2)):
                continue
            subgroup={identity}
            for p in choice:
                subgroup|={compose(p,q) for q in list(subgroup)}
            if len(subgroup)==2**length:
                best=choice
                break
    return [[[i,j] for i,j in enumerate(p) if i<j] for p in best]


def make(record,g):
    weights=quantize(record,g)
    atoms=local_atoms(record['points'],record['extra'],record['operators'])
    seed={}
    for w,atom in zip(weights,atoms):
        for m,v in atom.items():
            add(seed,m,w*v)
    syms=group()
    orbit=Counter(translated(seed,sym) for sym in syms)
    mult=F(4,len(syms))
    denom=lcm(*((mult*x).denominator for x in seed.values()))
    aggregate={}
    terms=[]
    for key,count in sorted(orbit.items()):
        rows=[]
        for word,v in key:
            val=mult*v*denom
            assert val.denominator==1
            rows.append([int(val),[list(j) for j in word]])
            add(aggregate,norm_word(word),mult*v*count)
        inv=involutions(dict(key))
        term={'weight':count,'matrix':rows,'shift_bits':19}
        if inv:
            term['involutions']=inv
        terms.append(term)
    # Independent target expansion by physical spin bonds in an eight-site period.
    target={():F(3)}
    for z in (0,1):
        for x,y in product(range(2),repeat=2):
            s=(x,y,z)
            for q in ((x+1,y,z),(x,y+1,z)):
                for word,v in dot([s],[q]).items():
                    add(target,norm_word(word),g*v)
        for x in (0,1):
            pair=dimer_at(x,x,z)
            for word,v in dot(pair[:1],pair[1:]).items():
                add(target,norm_word(word),v)
            for word,v in dot(pair,dimer_at(x,x,z+1)).items():
                add(target,norm_word(word),F(9,100)*v)
    if aggregate!=target:
        diff=set(aggregate)|set(target)
        raise ValueError([(m,str(aggregate.get(m,0)-target.get(m,0))) for m in diff if aggregate.get(m)!=target.get(m)][:3])
    return {'claim':'ground_state','g':g.as_integer_ratio(),'h':[9,100],'denominator':denom,'terms':terms}


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('input',type=Path);p.add_argument('g',type=F);p.add_argument('folder',type=Path)
    a=p.parse_args(); out=make(json.loads(a.input.read_text()),a.g)
    a.folder.mkdir(exist_ok=True,parents=True)
    (a.folder/'certificate.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(len(group()),len(out['terms']),len(out['terms'][0]['matrix']),len(out['terms'][0].get('involutions',[])))
