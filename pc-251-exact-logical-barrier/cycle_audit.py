"""Independent replay. Quotient physical error words directly by the stabilizers.

This version enumerates all 686 single-X moves at every reached syndrome, with
no use of the logical basis, precomputed labels or adjacency filtering.
"""
from collections import deque
import json


def audit():
    L,N = 7,343
    def cell(x,y,z):
        return x%L+L*(y%L)+L*L*(z%L)
    def mask(indices):
        out = 0
        for i in indices:
            out ^= 1 << i
        return out
    F,G = [],[]
    for i in range(N):
        x,y,z = i%L,(i//L)%L,i//(L*L)
        F.append(mask((i,cell(x+1,y,z),cell(x,y+1,z))))
        G.append(mask((i,cell(x+1,y+1,z),cell(x,y,z+1))))
    pivots = {}
    for f,g in zip(F,G):
        row = g ^ (f << N)
        while row:
            k = row.bit_length()-1
            if k not in pivots:
                pivots[k] = row
                break
            row ^= pivots[k]
    ordered = sorted(pivots,reverse=True)
    def normal(row):
        for k in ordered:
            if row & (1<<k):
                row ^= pivots[k]
        return row
    steps = [(s,normal(1<<q)) for q,s in enumerate(F+G)]
    representatives = {0:0}
    queue = deque([0])
    edge_count = 0
    while queue:
        old = queue.popleft()
        word = representatives[old]
        for defect,flip in steps:
            new = old ^ defect
            if new.bit_count() > 4:
                continue
            edge_count += 1
            if new in representatives:
                assert representatives[new]==word^flip
            else:
                representatives[new]=word^flip
                queue.append(new)
    assert (len(pivots),len(representatives),edge_count)==(337,36016,96040)
    return {"X_stabilizer_rank":len(pivots),"vertices":len(representatives),
            "single_qubit_moves_tested":len(representatives)*len(steps),
            "undirected_edges":edge_count//2,"independent_graph_cycles":edge_count//2-len(representatives)+1,
            "cycles_trivial_modulo_physical_X_stabilizers":True}


if __name__=="__main__":
    print(json.dumps(audit(),indent=2))
