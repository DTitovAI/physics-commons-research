"""Exact spectral projectors for the four-spin open J1-J2 square in a bit basis."""
from fractions import Fraction as F
from itertools import combinations
import json


def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def minus(a,scalar):
    return [[x-scalar*int(i==j) for j,x in enumerate(row)] for i,row in enumerate(a)]


def check():
    d=16
    eye=[[int(i==j) for j in range(d)] for i in range(d)]
    ham=[[F(0) for _ in range(d)] for _ in range(d)]
    for i,j in combinations(range(4),2):
        distance=abs(i//2-j//2)+abs(i%2-j%2)
        coupling=F(1) if distance==1 else F(1,2)
        for x in range(d):
            y=x
            if (x>>i)&1 != (x>>j)&1:
                y ^= (1<<i)|(1<<j)
            ham[y][x]+=coupling/2
            ham[x][x]-=coupling/4
    levels=[F(-7,4),F(-3,4),F(-1,4),F(5,4)]
    projectors=[]
    for e in levels:
        p=eye
        for f in levels:
            if e!=f:
                p=[[v/(e-f) for v in row] for row in mul(p,minus(ham,f))]
        assert mul(p,p)==p and all(p[i][j]==p[j][i] for i in range(d) for j in range(d))
        assert mul(ham,p)==[[e*v for v in row] for row in p]
        projectors.append(p)
    assert all(sum(p[i][j] for p in projectors)==eye[i][j] for i in range(d) for j in range(d))
    ranks=[sum(p[x][x] for x in range(d)) for p in projectors]
    assert ranks==[1,4,6,5]
    for x in (0b0110,0b1001):
        assert projectors[0][x][x]==F(1,3)
    return {"levels":[str(e) for e in levels],"multiplicities":[int(r) for r in ranks],
            "ground_space_weight_on_either_neel_product":"1/3","gap":"1"}


if __name__ == "__main__":
    print(json.dumps(check(),indent=2))
