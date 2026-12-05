"""Generate an independent n=6 control tensor for the constructive checker."""
from itertools import combinations, product
from pathlib import Path
import json

G = [
    [0,1,0,0,1,3,2,3], [1,0,0,2,0,2,1,0],
    [0,0,0,1,3,1,3,1], [0,2,1,0,0,3,3,3],
    [1,0,3,0,0,0,2,1], [3,2,1,3,0,0,3,0],
    [2,1,3,3,2,3,0,2], [3,0,1,3,1,0,2,0],
]


def mul(a,b):
    value = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
    return value ^ (7 if value & 4 else 0)  # w^2+w+1


def full_rank(rows):
    a = [row.copy() for row in rows]
    for k in range(len(a)):
        pivot = next((j for j in range(k,len(a)) if a[j][k]), None)
        if pivot is None:
            return False
        a[k],a[pivot] = a[pivot],a[k]
        inverse = next(z for z in (1,2,3) if mul(z,a[k][k]) == 1)
        a[k] = [mul(z,inverse) for z in a[k]]
        for i in range(k+1,len(a)):
            factor = a[i][k]
            a[i] = [x ^ mul(factor,y) for x,y in zip(a[i],a[k])]
    return True


def generate():
    for p,q in combinations(range(2,8),2):
        rows = (0,1,p,q)
        cross = [[G[i][j] for j in range(8) if j not in rows] for i in rows]
        assert full_rank(cross)
    edges = [(i,j,G[i][j]) for i,j in combinations(range(8),2) if G[i][j]]
    plane = []
    for x in product(range(4),repeat=8):
        phase = 0
        for i,j,g in edges:
            phase ^= mul(g,mul(x[i],x[j]))
        trace = phase ^ mul(phase,phase)
        assert trace in (0,1)
        plane.append(1-2*trace)
    return {'n':6,'real':[plane]}


if __name__ == '__main__':
    target = Path(__file__).parent/'submission'/'code.json'
    target.write_text(json.dumps(generate(),separators=(',',':'))+'\n')
    print('15 invertible cuts; 65536 integer amplitudes')
