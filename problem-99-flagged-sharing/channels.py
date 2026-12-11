"""Export the actual dimension-eleven trace-preserving pair in real rational coordinates.

Only the four matrices printed in equation (7.1) are shared with the effect verifier.
The optional output is the exact input consumed by the participant checker.
"""
import json
import sys
from itertools import combinations, product
from pathlib import Path
from verify import M


def symmetric_columns():
    # Twice an orthonormal symmetric basis. Rotate pairs of off-diagonal
    # coordinates by the real two-dimensional Hadamard matrix.
    columns = [[(i,i,2)] for i in range(4)]
    off_diagonal = list(combinations(range(4), 2))
    for k in range(0, 6, 2):
        (i,j), (a,b) = off_diagonal[k:k+2]
        for sign in (1, -1):
            columns.append([(i,j,1),(j,i,1),(a,b,sign),(b,a,sign)])
    for x,col in enumerate(columns):
        for y,row in enumerate(columns):
            dot = sum(v*w for i,j,v in col for a,b,w in row if (i,j)==(a,b))
            assert dot == 4*int(x==y)
    return columns


def compressed_kraus(r, s, columns):
    def entry(a, b, col):
        return sum(v*(M[i][r][a]*M[j][s][b] - M[i][r][b]*M[j][s][a])
                   for i,j,v in col)
    return [[entry(a,b,col) for col in columns] for a,b in combinations(range(4),2)]


def flagged_matrix(inputs, outputs, live, scale):
    dim = 11
    flag = dim-1
    jmat = [[0]*(dim*dim) for _ in range(dim*dim)]
    for i,j in product(range(dim-1), repeat=2):
        loss = scale * int(i==j)
        if i<inputs and j<inputs:
            for b,d in product(range(outputs), repeat=2):
                val = live(i,j,b,d)
                jmat[i*dim+b][j*dim+d] = val
                if b==d:
                    loss -= val
        jmat[i*dim+flag][j*dim+flag] = loss
    jmat[-1][-1] = scale
    for i,j in product(range(dim), repeat=2):
        assert sum(jmat[i*dim+b][j*dim+b] for b in range(dim)) == scale*int(i==j)
        for b,d in product(range(dim), repeat=2):
            assert jmat[i*dim+b][j*dim+d] == jmat[j*dim+d][i*dim+b]
            # These particular maps are invariant under output transposition.
            assert jmat[i*dim+b][j*dim+d] == jmat[i*dim+d][j*dim+b]
    return {"scale":scale, "lower":[row[:i+1] for i,row in enumerate(jmat)]}


def generate():
    cols = symmetric_columns()
    mats = [compressed_kraus(r,s,cols) for r,s in product(range(6),repeat=2)]
    signs = (1,-1,1,1,-1,1)
    dual = [[[signs[i]*v for v in c[5-i]] for i in range(6)] for c in mats]
    tr = sum(a*a for c in mats for row in c for a in row)
    assert tr % 8 == 0 and tr // 8 == 1485979
    scale = 8+tr
    def first(i,j,b,d):
        return sum(c[b][j]*c[d][i] for c in mats)
    def second(i,j,b,d):
        return sum(c[j][b]*c[i][d] for c in dual)
    return {"dimension":11, "first":flagged_matrix(10,6,first,scale),
            "second":flagged_matrix(6,10,second,scale)}


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv)>1 else Path("submission/certificate.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(generate(), separators=(",",":"))+"\n")
