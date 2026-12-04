"""Add good six-chamber insertion paths to smaller KK representatives."""
import argparse,json
from itertools import permutations
from pathlib import Path
from compact_geometry import construct,components
from connect import poles,cyc,labels


def patch_fibres(groups):
    index={t:i for i,g in enumerate(groups) for t in g}
    allpaths=[]
    for free in range(2,8):
        for rest in permutations(i for i in labels[1:] if i!=free):
            if any(tuple(sorted(p)) not in poles for p in cyc((1,)+rest)):
                continue
            orders={rest[:i]+(free,)+rest[i:] for i in range(6)}
            group=frozenset(index[t] for t in orders)
            assert {t for i in group for t in groups[i]}==orders
            allpaths.append(group)
    return allpaths


def connect_patch(active,graph,paths,limit):
    seen={active}
    queue=[(active,[])]
    for j in range(limit+1):
        next_gen=[]
        for sets,route in queue:
            cc=components(sets,graph)
            if len(cc)==1:return sets,route
            if j==limit:continue
            for i,p in enumerate(paths):
                if not p.isdisjoint(sets):continue
                ne=p|frozenset().union(*(graph[k] for k in p))
                if sum(bool(ne&c) for c in cc)<2:continue
                new=sets|p
                if new in seen:continue
                seen.add(new);next_gen.append((new,route+[i]))
        queue=next_gen
    return None
