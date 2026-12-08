"""Enumerate equality cases of the sharp edge bound. No LP solver is used."""
from itertools import combinations, permutations, product
from collections import Counter, defaultdict
import argparse
import json
from verify import certify, readgraphs
from universe import ROOT, TERM, bits, require, functions, crossing, FULL

def assignments(ray, h, graph):
    names, edges, caps, may, equal = certify(ray,h,len(graph))
    n = len(may)
    p = sum(1<<i for i,j in enumerate(may) if caps[j]==2)
    q = sum(1<<i for i,j in enumerate(may) if caps[j]==3)
    require(all(caps[i] in (1,2,3) for i in may), 'capacity alphabet')
    def wt(x):
        return x.bit_count()+(x&p).bit_count()+2*(x&q).bit_count()
    E = [edges[i] for i in may]
    obj = json.loads((ROOT/'certificates'/f'{ray}.json').read_text())
    masks = obj['cuts']
    inc = [crossing(E,m) for m in masks]
    forbidden = [0]*n
    for j,i in enumerate(may):
        costs = [0]*n
        for k,v in obj['proofs'][i][1]:
            for t in inc[k]:
                costs[t] += v
        for t,val in enumerate(costs):
            if val<0 and t!=j:
                forbidden[t] |= 1<<j
                forbidden[j] |= 1<<t
    terms = {(sum(1<<j for j in crossing(E,m)), h[m&FULL]) for m in equal}
    allmask = (1<<n)-1
    clauses = sorted(terms, key=lambda t:(t[0].bit_count(),t))
    # Equalities share many summands. Add consequences obtained by cancellation.
    for _ in range(2):
        index = defaultdict(list)
        for s,b in clauses:
            for k in bits(s):
                index[k].append((s,b))
        extra = set()
        for s,b in clauses:
            if not s or s.bit_count()>45:
                continue
            for t,c in index[(s&-s).bit_length()-1]:
                if t!=s and (s&t)==s and (t^s).bit_count()<=26:
                    extra.add((t^s,c-b))
        clauses = sorted(set(clauses)|extra,key=lambda t:(t[0].bit_count(),t))
    sizes = [m.bit_count() for m in forbidden]
    nodes = 0
    def visit(on,off):
        nonlocal nodes
        nodes += 1
        while True:
            if on&off:
                return
            mask = allmask^(on|off)
            incl = excl = 0
            choice = 0
            for s,req in clauses:
                t = s&mask
                rem = req-wt(s&on)
                extra = wt(t)-rem
                if min(rem,extra)<0:
                    return
                if not t:
                    continue
                if rem==0:
                    excl |= t
                elif extra==0:
                    incl |= t
                else:
                    if rem<3:
                        excl |= t&q
                    if rem<2:
                        excl |= t&p
                    if extra<3:
                        incl |= t&q
                    if extra<2:
                        incl |= t&p
                    if not choice or t.bit_count()<choice.bit_count():
                        choice = t
                if (incl&excl) or (incl|excl).bit_count()>5:
                    break
            if not (incl|excl):
                break
            for j in bits(incl):
                excl |= forbidden[j]
            on |= incl
            off |= excl
        if not mask:
            yield [(names[E[j][0]],names[E[j][1]],caps[may[j]]) for j in bits(on)]
            return
        j = max(bits(choice or mask),key=lambda x:sizes[x])
        yield from visit(on|(1<<j),off|forbidden[j])
        yield from visit(on,off|(1<<j))
    yield from visit(0,0)
    print('  search nodes',nodes,flush=True)

def canonical(g):
    # Fixed terminal labels. Group bulk vertices by their full terminal incidence,
    # then minimize the internal adjacency data within each equal group.
    nb = defaultdict(dict)
    for a,b,w in g:
        nb[a][b] = nb[b][a] = w
    buckets = defaultdict(list)
    for v in nb:
        if v not in TERM:
            buckets[tuple(nb[v].get(t,0) for t in TERM)].append(v)
    groups = sorted(buckets)
    out = []
    for choice in product(*(permutations(buckets[k]) for k in groups)):
        order = list(TERM)+[v for group in choice for v in group]
        out.append(tuple(nb[a].get(b,0) for a,b in combinations(order,2)))
    return min(out)

def splitting(g,h):
    nb = defaultdict(list)
    for i,(a,b,w) in enumerate(g):
        nb[a].append(i)
        nb[b].append(i)
    for t,idx in nb.items():
        if t in TERM:
            continue
        for size in range(3,len(idx)-2):
            for group in combinations(idx,size):
                if idx[0] not in group:
                    continue
                def rep(i,v):
                    return t+'s' if v==t and i in group else v
                test = [(rep(i,a),rep(i,b),w) for i,(a,b,w) in enumerate(g)]
                if functions(test)==h:
                    yield test

def classify(ray, g):
    h = functions(g)
    accepted = {}
    raw = valid = split = 0
    for candidate in assignments(ray,h,g):
        raw += 1
        if len(candidate)!=len(g):
            continue
        nd = Counter(v for a,b,w in candidate for v in (a,b) if v not in TERM)
        if any(v<3 for v in nd.values()):
            continue
        if functions(candidate)!=h:
            continue
        valid += 1
        accepted[canonical(candidate)] = candidate
    require(canonical(g) in accepted, 'missing witness class')
    for a in accepted.values():
        split += sum(1 for _ in splitting(a,h))
    print(ray, 'candidates',raw,'valid',valid,'terminal-labelled classes',len(accepted),
          'admissible splits',split,flush=True)
    require(not split, 'refinement requires additional analysis')
    forms = list(accepted.values())
    # Terminal permutations preserving the entire function, including the purifier.
    group = []
    for perm in permutations(range(7)):
        if any(h[1<<k]!=h[1<<perm[k]] for k in range(7)):
            continue
        if all(h[m]==h[sum(1<<perm[k] for k in bits(m))] for m in range(128)):
            group.append(dict(zip(TERM,(TERM[k] for k in perm))))
    orbits = set()
    for a in forms:
        keys = {canonical([(p.get(x,x),p.get(y,y),w) for x,y,w in a]) for p in group}
        require(keys<=accepted.keys(),'missing symmetry image')
        orbits.add(min(keys))
    counts = sorted({len({v for x,y,w in a for v in (x,y) if v not in TERM}) for a in forms})
    require(all(w in (1,2) for a in forms for x,y,w in a), 'weight alphabet')
    print('  symmetry group',len(group),'orbits',len(orbits),'bulk counts',counts,flush=True)
    return forms
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('rays',type=int,nargs='*')
    p.add_argument('--export',help='write a JSON catalogue of the minimizers to this path')
    a=p.parse_args()
    graphs=readgraphs()
    out = {r:classify(r,graphs[r]) for r in (a.rays or graphs)}
    if a.export:
        from pathlib import Path
        Path(a.export).write_text(json.dumps(out,indent=1)+'\n')
