"""Count small first-passage paths independently and check a frustrated strip by transfer."""
from functools import lru_cache
from itertools import product
from math import comb, factorial
import json


def boundary_checks():
    offsets = [(x, y) for x in range(-1,2) for y in range(-1,2) if (x,y) != (0,0)]
    num_cycles = 0
    enclosing = 0
    def edge(a, b):
        return tuple(sorted((a,b)))
    for mask in range(1 << len(offsets)):
        vertices = {(0,0)} | {v for bit,v in enumerate(offsets) if mask & (1<<bit)}
        boundary = {}
        for x,y in sorted(vertices):
            corners = [(2*x-1,2*y-1),(2*x+1,2*y-1),(2*x+1,2*y+1),(2*x-1,2*y+1)]
            for a,b in zip(corners,corners[1:]+corners[:1]):
                pair = edge(a,b)
                if pair in boundary:
                    del boundary[pair]
                else:
                    boundary[pair] = (x,y)
        neighbors = {}
        for a,b in boundary:
            neighbors.setdefault(a,set()).add(b)
            neighbors.setdefault(b,set()).add(a)
        assert all(len(ns)%2 == 0 for ns in neighbors.values())
        def groups(edges):
            weights = {}
            for a,b in edges:
                u = boundary[(a,b)]
                w = 1 + abs(3*a[0]+2*a[1]+7*b[0]-b[1])%11
                weights[u] = weights.get(u,0)+w
            return list(weights.values())
        all_weights = groups(boundary)
        possible = 1
        for w in all_weights:
            possible |= possible << w
        half = sum(all_weights)//2
        partition = (possible & ((1 << (half+1))-1)).bit_length()-1
        surrounding = 0
        while any(neighbors.values()):
            start = next(a for a,ns in neighbors.items() if ns)
            walk = [start]
            used = set()
            while True:
                a = walk[-1]
                nxt = min(b for b in neighbors[a] if edge(a,b) not in used)
                used.add(edge(a,nxt))
                if nxt in walk:
                    cycle = walk[walk.index(nxt):] + [nxt]
                    break
                walk.append(nxt)
            edges = [edge(a,b) for a,b in zip(cycle,cycle[1:])]
            for a,b in edges:
                neighbors[a].remove(b)
                neighbors[b].remove(a)
            num_cycles += 1
            if sum(a[0] == b[0] and a[0] > 0 and a[1] < 0 < b[1] for a,b in edges)%2:
                weights = groups(edges)
                assert 2*partition >= sum(weights)-max(weights)
                surrounding += 1
        assert surrounding%2 == 1
        enclosing += surrounding
    return {"blocks_containing_origin":256, "simple_boundary_cycles":num_cycles,
            "enclosing_cycles_budget_checked":enclosing}


def paths(height, extra):
    limit = height+extra
    counts = [0]*(extra+1)
    def search(x, y, visited):
        used = len(visited)-1
        if y == height:
            counts[used-height] += 1
            return
        if used+height-y > limit:
            return
        for a, b in ((x, y+1), (x, y-1), (x+1, y), (x-1, y)):
            if b >= 0 and (a, b) not in visited:
                search(a, b, visited | {(a, b)})
    search(0, 0, {(0, 0)})
    for k, n in enumerate(counts):
        coefficient = comb(height+k, k)
        assert 0 < n <= coefficient*4**k
        assert coefficient*factorial(height)*factorial(k) == factorial(height+k)
    return counts


def strip_control():
    cols = list(product((-1, 1), repeat=2))
    vertical = [7, -5, 11, 8]
    horizontal = [(4, -3), (2, 6), (-4, 1)]
    def column(i, s):
        return -vertical[i]*s[0]*s[1]
    def link(i, s, t):
        return -sum(j*a*b for j, a, b in zip(horizontal[i], s, t))
    def minima(left, right):
        # Enumerate spin products only on the second vertical bond.
        out = {}
        for sign in (-1, 1):
            @lru_cache(None)
            def transfer(i, s):
                if i == 0:
                    return column(i, s)-sum(a*b for a,b in zip(left,s))
                prior = [t for t in cols if i != 2 or t[0]*t[1] == sign]
                return column(i,s)+min(transfer(i-1,t)+link(i-1,t,s) for t in prior)
            out[sign] = min(transfer(3,s)-sum(a*b for a,b in zip(right,s)) for s in cols)
        return out
    free = minima((0,0), (0,0))
    gap = abs(free[1]-free[-1])
    guaranteed = 0
    for left in cols:
        for right in cols:
            actual = minima(left, right)
            for sign in (-1,1):
                energies = []
                for states in product(cols, repeat=4):
                    if states[1][0]*states[1][1] != sign:
                        continue
                    energy = sum(column(i,s) for i,s in enumerate(states))
                    energy += sum(link(i,states[i],states[i+1]) for i in range(3))
                    energy -= sum(a*b for a,b in zip(left,states[0]))
                    energy -= sum(a*b for a,b in zip(right,states[-1]))
                    energies.append(energy)
                assert actual[sign] == min(energies)
            if gap > 4:
                assert min(actual,key=actual.get) == min(free,key=free.get)
                assert actual[1] != actual[-1]
                guaranteed += 1
    assert guaranteed == 16
    return {"free_sector_energies":free,"uniform_gap":gap,
            "boundary_budget":4,"boundary_assignments":guaranteed}


if __name__ == "__main__":
    print(json.dumps({"first_hit_simple_paths_by_extra_length":{h:paths(h,5) for h in range(1,6)},
                      "full_plane_finite_boundaries":boundary_checks(),
                      "transfer_matrix_control":strip_control()},indent=2))
