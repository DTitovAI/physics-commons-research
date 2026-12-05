"""Enumerate the small exceptional boxes with a matching-tuple representation."""
from functools import lru_cache
import json


def components(h,w):
    n=h*w
    # Independent coordinates: the diagonal slopes down-left. Reflection
    # in the horizontal axis identifies this with the C++ enumerator.
    sites=list(range(n))
    def adjacent(a,b):
        ya,xa=divmod(a,w);yb,xb=divmod(b,w)
        return (xb-xa,yb-ya) in [(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]
    @lru_cache(None)
    def all_match(remaining):
        if not remaining:return ((),)
        a,*rest=remaining
        return tuple(((a,b),)+m for b in rest if adjacent(a,b)
                     for m in all_match(tuple(j for j in rest if j!=b)))
    matchings=all_match(tuple(sites))
    unused=set(map(frozenset,matchings));result=[]
    while unused:
        s=min(unused,key=lambda a:sorted(a));unused.remove(s)
        component=[s]
        for a in component:
            # Perfect matchings at symmetric difference exactly four differ
            # by one four-cycle in a simple loopless graph.
            neighbors=[z for z in unused if len(a^z)==4]
            unused.difference_update(neighbors);component.extend(neighbors)
        result.append(sorted([sorted(z) for z in component]))
    return sorted(result,key=lambda c:(len(c),c))


def run():
    out=[]
    for h,w in [(3,4),(4,4)]:
        parts=components(h,w)
        out.append({'height':h,'width':w,'component_sizes':[len(c) for c in parts],
                    'one_proper_closed_component':parts[0]})
    return out

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
