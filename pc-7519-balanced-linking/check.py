"""Exact tests on finite centered laws with dependent samples allowed in a draw."""
from fractions import Fraction as Q
from itertools import product
from math import prod

def det(cols):
    if not cols:
        return 1
    return sum((-1)**i*col[0]*det([v[1:] for v in cols[:i]+cols[i+1:]]) for i,col in enumerate(cols))
def weights(x):
    a = [(-1)**i*det(x[:i]+x[i+1:]) for i in range(len(x))]
    return [sum(a)*v for v in a],a[0]**2
for r in range(4):
    law = [tuple((j+1)*int(i==j) for j in range(r)) for i in range(r)]
    law += [tuple(-1 for j in range(r)), (0,)*r]
    masses = [Q(1,j+1) for j in range(r)]+[Q(1),Q(2)]
    prob = [p/sum(masses) for p in masses]
    n = len(law)
    assert all(sum(p*v[j] for p,v in zip(prob,law))==0 for j in range(r))
    moment = 0
    cond = [[0]*n for j in range(r+1)]
    for idx in product(range(n),repeat=r+1):
        x = [law[i] for i in idx]
        p = prod(prob[i] for i in idx)
        w, d = weights(x)
        moment += p*d
        assert all(sum(a*v[j] for a,v in zip(w,x))==0 for j in range(r))
        for j,i in enumerate(idx):
            cond[j][i] += p*w[j]/prob[i]
    assert moment>0 and all(a==moment for row in cond for a in row)
    g = [[(i+1)*(j+3)-2*j for j in range(n)] for i in range(n)]
    target = sum(prob[i]*prob[j]*g[i][j] for i,j in product(range(n),repeat=2))
    calc = sum(sum(row[i] for row in cond)*sum(row[j] for row in cond)*prob[i]*prob[j]*g[i][j]
               for i,j in product(range(n),repeat=2))
    assert calc==target*((r+1)*moment)**2
    assert r==0 or calc != target*moment**2
    print("rank",r,"draws",n**(r+1),"D",moment,"conditional weights and normalization passed")
