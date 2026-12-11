"""Compare the transfer calculation with exhaustive original-graph colouring counts."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json


def path_weight(q, length, a, b):
    numerator = (q-1)**length + (-1)**length * (q-1 if a == b else -1)
    assert numerator % q == 0
    return numerator // q


def kappa(q, length):
    return F(q, 2*(q-1)**length+(q-2)*(-1)**length)


def transfer_and_field_checks():
    count = 0
    tight = 0
    for q in (3,4,5):
        table = [[int(a==b) for b in range(q)] for a in range(q)]
        for length in range(1,8):
            table = [[sum(row)-row[b] for b in range(q)] for row in table]
            assert all(table[a][b] == path_weight(q,length,a,b)
                       for a,b in product(range(q),repeat=2))
            if length < 2:
                continue
            coefficient = kappa(q,length)
            best = F(0)
            # Endpoint permutations reduce neighbour changes to colour 0 versus 1.
            for field in product(range(3),repeat=q):
                if not any(field):
                    continue
                p = [x*y for x,y in zip(field,table[0])]
                new = [x*y for x,y in zip(field,table[1])]
                S,V = sum(p),sum(new)
                tv = F(sum(abs(x*V-y*S) for x,y in zip(p,new)),2*S*V)
                assert tv <= coefficient
                best = max(best,tv)
                count += 1
            assert best == coefficient
            tight += 1
    return count,tight


def pin_checks():
    # Three different corridors surround a cycle; both endpoint and internal pins occur.
    paths = ((0,3,1),(1,4,5,2),(2,6,0))
    edges = [(u,v) for path in paths for u,v in zip(path,path[1:])]
    q = 3
    colourings = [c for c in product(range(q),repeat=7) if all(c[u]!=c[v] for u,v in edges)]
    tested = 0
    for size in (0,1,2,3):
        for sites in combinations(range(7),size):
            exact = {}
            for c in colourings:
                key = tuple(c[i] for i in sites)
                exact.setdefault(key,Counter())[c[:3]] += 1
            for colours in product(range(q),repeat=size):
                pins = dict(zip(sites,colours))
                induced = Counter()
                for ends in product(range(q),repeat=3):
                    if any(i<3 and ends[i]!=c for i,c in pins.items()):
                        continue
                    ways = 1
                    for path in paths:
                        fixed = [(0,ends[path[0]])]
                        fixed += [(j,pins[x]) for j,x in enumerate(path[1:-1],1) if x in pins]
                        fixed += [(len(path)-1,ends[path[-1]])]
                        for (i,a),(j,b) in zip(fixed,fixed[1:]):
                            ways *= path_weight(q,j-i,a,b)
                    if ways:
                        induced[ends] = ways
                assert induced == exact.get(colours,{})
                tested += 1
    return len(colourings),tested


def star_checks():
    # Star of base degree four with four different fixed exterior colours.
    # Vertices 0..4 belong to the updated block, 5..8 are its endpoints.
    adj = [{1,2,3,4},{0,5},{0,6},{0,7},{0,8},{1},{2},{3},{4}]
    states = [s+(0,1,2,3) for s in product(range(4),repeat=5)
              if all(s[0]!=s[i] and s[i]!=i-1 for i in range(1,5))]
    maximum = 0
    for start in states:
        for target in states:
            current = list(start)
            steps = 0
            for v in range(5):
                col = target[v]
                if current[v]==col:
                    continue
                for u in sorted(adj[v]):
                    if current[u]!=col:
                        continue
                    assert v<u<5 and len(adj[u])<=2
                    forbidden = {col} | {current[x] for x in adj[u]}
                    new = min(set(range(4)) - forbidden)
                    current[u] = new
                    steps += 1
                assert all(current[x]!=col for x in adj[v])
                current[v] = col
                steps += 1
            assert tuple(current)==target and steps<=4+1+3*5
            maximum = max(maximum,steps)
    return len(states)**2,maximum


def main():
    fields,sharp = transfer_and_field_checks()
    states,pins = pin_checks()
    routes,max_len = star_checks()
    frozen = tuple(i%3 for i in range(12))
    assert all(len({frozen[(i-1)%12],frozen[i],frozen[(i+1)%12]})==3 for i in range(12))
    assert 10*kappa(3,4)==F(10,11) and 10*kappa(4,4)==F(10,41)
    print(json.dumps({"enumerated_cycle_colourings":states,"pin_assignments_compared":pins,
                      "conditional_fields_compared":fields,"sharp_edge_constants_attained":sharp,
                      "four_colour_star_transitions":routes,"max_observed_route_length":max_len,
                      "base_degree_10_length_4_three_colour_row_sum":"10/11",
                      "base_degree_10_length_4_four_colour_row_sum":"10/41",
                      "frozen_three_colour_cycle_length":len(frozen)},indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
