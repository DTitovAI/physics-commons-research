"""Rational stationary points with freely specified axis offset."""
from fractions import Fraction as Q

def det(h):
    return h[0][0]*h[1][1]-h[0][1]*h[1][0]

def psd(h):
    return det(h)>=0 and h[0][0]>=0 and h[1][1]>=0

counts = [0,0,0]
wrong = 0
for y,r in ((Q(-3,4),Q(5,4)),(Q(-4,3),Q(5,3)),(Q(-5,12),Q(13,12))):
    assert 1+y*y == r*r
    d = [(Q(1), y),(Q(-1), y)]
    for i in range(1,19):
        for j in range(1,19):
            w = [Q(i,10),Q(j,10)]
            t = sum(w)-1
            if t<=0:
                continue
            masses = [x*r**3 for x in w]
            o = (w[1]-w[0],-t*y)
            assert o[1]>0 and all(m>0 for m in masses)
            for k in range(2):
                assert (0,y)[k]-o[k] == sum(masses[h]*d[h][k]/r**3 for h in range(2))
            A = [[3*sum(w[h]*d[h][u]*d[h][v]/r**2 for h in range(2))
                  -t*(u==v) for v in range(2)] for u in range(2)]
            B = [[sum(d[u][h]*d[v][h] for h in range(2))/t
                  -r**2/(3*w[u])*(u==v) for v in range(2)] for u in range(2)]
            assert det(A)*r**4/(9*w[0]*w[1]) == t*t*det(B)
            assert psd(A) == psd(B)
            counts[0 if det(A)>0 else 1 if det(A)<0 else 2] += 1
            wrong += det(A)*r**4/(9*w[0]*w[1]) != det(B)
assert min(counts[:2])>0 and wrong>0
print('Stationary Hessians, positive / indefinite / singular', *counts)
print('Cases detecting a missing squared factor',wrong)
# y=-1/2 gives singularity at total weight 5/2, since 3 y^2/(1+y^2)=3/5.
y = Q(-1,2)
s = Q(5,2)
assert 1-s+3*s*y*y/(1+y*y)==0
print('Separate exact far-side zero-eigenvalue control passed')
