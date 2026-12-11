"""Exact success effects for the two branches of the source's Proposition 8.1."""

from fractions import Fraction as F
from itertools import combinations, product
import json


# Equation (7.1) of the OpenAI preprint. The four arrays are numerical data.
M = [
    [[6,0,0,0],[0,6,0,0],[0,0,6,0],[0,0,0,6],[0,0,0,0],[0,0,0,0]],
    [[-12,0,0,0],[0,-6,0,0],[0,0,6,0],[0,0,0,12],[-6,0,6,6],[-6,-6,6,0]],
    [[0,6,-2,0],[6,6,0,2],[-2,0,10,0],[0,2,0,24],[0,0,0,6],[0,-6,6,-6]],
    [[0,0,-4,-3],[0,-2,-3,-4],[-4,-3,11,6],[-3,-4,6,25],[6,6,0,0],[0,-6,6,6]],
]
S = [(a,b) for a in range(4) for b in range(a,4)]
A = list(combinations(range(4),2))


def transpose(m):
    return list(zip(*m))


def times(a,b):
    cols = transpose(b)
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]


def diag(values):
    return [[v if i==j else 0 for j in range(len(values))] for i,v in enumerate(values)]


def kraus_integer(r,s):
    def entry(a,b,i,j):
        def ordered(t,u):
            return M[t][r][a]*M[u][s][b] - M[t][r][b]*M[u][s][a]
        return ordered(i,j) + (ordered(j,i) if i!=j else 0)
    return [[entry(a,b,i,j) for i,j in S] for a,b in A]


def alternating_dual():
    matrix = diag([0]*6)
    for i,(a,b) in enumerate(A):
        c,d = sorted(set(range(4))-{a,b})
        signs = [a,b,c,d]
        inversions = sum(signs[i]>signs[j] for i,j in combinations(range(4),2))
        matrix[A.index((c,d))][i] = (-1)**inversions
    return matrix


def sandwich(mats,x):
    n=len(mats[0])
    y=diag([0]*n)
    for m in mats:
        term=times(times(m,x),transpose(m))
        for i,j in product(range(n), repeat=2):
            y[i][j]+=F(term[i][j],2)
    return y


def leading_minors(m):
    # Exact symmetric elimination. All pivots used for these data are nonzero.
    mat=[[F(v) for v in row] for row in m]
    det=F(1)
    minors=[]
    for i in range(len(mat)):
        pivot=mat[i][i]
        assert pivot
        det*=pivot
        minors.append(det)
        for j in range(i+1,len(mat)):
            for k in range(i+1,len(mat)):
                mat[j][k]-=mat[j][i]*mat[i][k]/pivot
    return minors


def effect_limit(effect, metric, denom, live_budget=1):
    # The physical effect is metric^{-1/2} effect metric^{-1/2} / denom.
    def margins(k):
        r=[[live_budget*denom*metric[i][j]-k*v for j,v in enumerate(row)] for i,row in enumerate(effect)]
        return leading_minors(r)
    lo,hi=0,1
    while all(x>0 for x in margins(hi)):
        lo,hi=hi,2*hi
    while hi-lo>1:
        mid=(lo+hi)//2
        if all(x>0 for x in margins(mid)):
            lo=mid
        else:
            hi=mid
    assert all(v>0 for v in margins(lo))
    next_ms=margins(hi)
    negative=next(i for i,v in enumerate(next_ms,1) if v<0)
    return dict(largest_integer=lo, positive_minors=len(effect), next_negative_principal_order=negative)


def verify():
    for i,j,a,b in product(range(4), repeat=4):
        assert sum(M[i][r][a]*M[j][r][b] for r in range(6)) == sum(
            M[j][r][a]*M[i][r][b] for r in range(6))
    matrices=[kraus_integer(r,s) for r,s in product(range(6),repeat=2)]
    adjoints=[transpose(m) for m in matrices]
    metric=diag([1 if i==j else 2 for i,j in S])
    inv=diag([F(1,metric[i][i]) for i in range(10)])
    unit=diag([1]*6)
    K=alternating_dual()
    assert times(K,K)==unit
    first=sandwich(adjoints,unit)
    second=times(times(K,sandwich(matrices,inv)),K)
    tr1=sum(first[i][i]*inv[i][i] for i in range(10))
    tr2=sum(second[i][i] for i in range(6))
    assert tr1==tr2 and tr1.denominator==1
    denom=1+tr1
    forward=sandwich(adjoints,second)
    reverse=times(times(K,sandwich(matrices,times(times(inv,first),inv))),K)
    return {
        'trace_of_each_effect_before_scaling':int(tr1),
        'normalizing_denominator':int(denom),
        'one_step_first_exclusive':effect_limit(first,metric,denom),
        'one_step_second_exclusive':effect_limit(second,unit,denom),
        'two_steps_first_then_second_exclusive':effect_limit(forward,metric,denom**2),
        'two_steps_second_then_first_exclusive':effect_limit(reverse,unit,denom**2),
        'forward_nine_live_upper_bound':effect_limit(forward,metric,denom**2,9),
    }


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
