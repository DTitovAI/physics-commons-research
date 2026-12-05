"""Independent circular-coordinate formulas checked against raw permutation products."""
from collections import Counter
from itertools import combinations, permutations, product
from fractions import Fraction as Q
from math import prod
import json
import verify as geo

COS = (1, 0, -1, 0)
SIN = (0, 1, 0, -1)


def amplitudes(n):
    one = {tuple([j]):1 for j in range(n)}
    two = {p:1 for p in combinations(range(n),2)}
    edge_minus_diagonal = {p: (1 if (p[1]-p[0])%5 in (1,4) else -1) for p in two}
    return one,two,edge_minus_diagonal


def square(amplitude, n):
    result = Counter()
    for a,u in amplitude.items():
        for b,v in amplitude.items():
            result[tuple(int(j in a)-int(j in b) for j in range(1,n))] += u*v
    return result


def terms32(case):
    c0,c1,c2,c3 = {"C5":(230,46,23,-1), "D5+":(220,44,22,-2),
                   "F20_2":(240,48,24,-4),"per":(240,48,24,0)}[case]
    terms = Counter({(0,0,0,0):c0})
    for amp,coef in zip(amplitudes(5),(c1,c2,c3)):
        for k,v in square(amp,5).items():
            terms[k] += coef*v
    return [(k,c) for k,c in terms.items() if c]


def five(case):
    w = [(1-geo.character(case,p),p) for p in geo.PERMS if geo.character(case,p)!=1]
    terms = terms32(case)
    count = 0
    for chart in geo.CHARTS:
        n = [geo.direct(w,chart,t) for t in geo.GRID]
        grads = [geo.angular_grid(n,i) for i in range(4)]
        hh = {(i,j):geo.angular_grid(grads[i],j)
              for i in range(4) for j in range(i,4)}
        for m,t in enumerate(geo.GRID):
            angles = [2*s+u for s,u in zip(chart,t)]
            d = geo.denominator(t)
            cosine,sine = [],[]
            for k,c in terms:
                phase = sum(x*y for x,y in zip(k,angles))%4
                cosine.append((k,c*COS[phase]))
                sine.append((k,-c*SIN[phase]))
            assert n[m]*32 == d*sum(c for k,c in cosine)
            for i in range(4):
                assert 32*grads[i][m] == 4*d*sum(k[i]*c for k,c in sine)
                for j in range(i,4):
                    assert 32*hh[i,j][m] == -16*d*sum(k[i]*k[j]*c for k,c in cosine)
            count += 1
    return {"case":case,"projective_grid_evaluations":count,
            "derivatives_per_evaluation":14}


def four():
    # The two non-real A4 characters have the same real part. Odd permutations give zero.
    weights = []
    for p in permutations(range(4)):
        odd = sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
        fixed = sum(i==p[i] for i in range(4))
        char = 0 if odd else Q(-1,2) if fixed==1 else 1
        weights.append((1-char,p))
    one,two,_ = amplitudes(4)
    terms = Counter({(0,0,0):12})
    for amp,c in ((one,9),(two,1)):
        for k,v in square(amp,4).items():
            terms[k]+=c*v
    for t in product((-1,0,1),repeat=3):
        v = [(1,0)]+[(1,u) for u in t]
        a = [[x*z+y*w for z,w in v] for x,y in v]
        exact = sum(c*prod(a[i][p[i]] for i in range(4)) for c,p in weights)
        harmonic = sum(c*COS[sum(i*j for i,j in zip(k,t))%4] for k,c in terms.items())
        assert 8*exact == geo.denominator(t)*harmonic
    return {"case":"A4","interpolation_points":27}


def elementary_five():
    # A single dense chart is enough for the multi-quadratic identities.
    per = [(1,p) for p in geo.PERMS]
    neg, affine = [], []
    for p in geo.PERMS:
        a, b = (p[1]-p[0])%5, p[0]
        ok = all(p[j]==(a*j+b)%5 for j in range(5))
        neg.append((1-(int(a==1)-int(a==4))*ok,p))
        affine.append((1-int(ok),p))
    for t in geo.GRID:
        n = geo.direct(per,(0,)*4,t)
        assert n==geo.direct(neg,(0,)*4,t)
        assert 5*n==6*geo.direct(affine,(0,)*4,t)
    # The regular trial has e1=e2=0 and q*conjugate(q)=20 in Q[zeta_5].
    exponents = (0,1,3,2,4)
    s1, s2, q = [0]*5, [0]*5, [0]*5
    for j,u in enumerate(exponents):
        s1[u]+=1
        for h in (1,2):
            v=(u+exponents[(j+h)%5])%5
            s2[v]+=1
            q[v]+=1 if h==1 else -1
    norm = [sum(q[j]*q[(j-h)%5] for j in range(5)) for h in range(5)]
    norm[0]-=20
    assert all(len(set(poly))==1 for poly in (s1,s2,norm))
    for name in geo.CASES:
        for a in range(1,5):
            for b in range(5):
                order = [(a*j+b)%5 for j in range(5)]
                inverse=[order.index(j) for j in range(5)]
                for p in geo.PERMS:
                    conjugate=tuple(inverse[p[order[j]]] for j in range(5))
                    assert geo.character(name,p)==geo.character(name,conjugate)
    return {"elementary_identities_grid":81,"regular_trial_q_squared":20,
            "character_conjugations":3*20*120}


if __name__ == "__main__":
    print(json.dumps([four(),elementary_five()]+[five(case) for case in geo.CASES],sort_keys=True))
