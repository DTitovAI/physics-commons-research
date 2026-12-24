"""Formal checks on a family of one-loop flows with extra higher coefficients."""
import json, math
from fractions import Fraction as Q
N=18
def mul(a,b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(N+1)]
def shift(h,p,beta):
    out=p.copy()
    v=p.copy()
    for k in range(1,N//2+1):
        v=mul(beta,[(j+1)*v[j+1] for j in range(N)]+[0])
        v=[t*h/Q(k) for t in v]
        out=[x+y for x,y in zip(out,v)]
    return out
def diff(h,p,beta):
    return [x-y for x,y in zip(shift(h,p,beta),p)]
tested=0
for b in [Q(1,11),Q(1),Q(13,4)]:
    for a in [Q(1,5),Q(9)]:
        for extra in [-2,0,1]:
            beta=[Q(0)]*(N+1)
            beta[3:6]=[b,Q(extra),Q(5)]
            p=[0]*(N+1)
            p[4:8]=[a,Q(7),Q(-2),Q(13)]
            v=p.copy()
            coeff=a
            for i,h in enumerate([Q(3,2),Q(-1,5),Q(1,13),Q(2),Q(1,2),Q(-3)],1):
                v=diff(h,v,beta)
                coeff*=2*b*h*(i+1)
                assert not any(v[:4+2*i]) and v[4+2*i]==coeff
                tested+=1
            first=diff(1,p,beta)
            second=diff(1,first,beta)
            assert a*second[8]/first[6]**2==Q(3,2)
# Count differences in an oscillatory example with the correct leading limit.
def signal(L):return (1+math.sin(L)/math.sqrt(L))/(L*L)
assert all(abs((signal(t-1)/signal(t)-1)*math.sqrt(t))>.6 for t in [2*math.pi*k for k in (100,1000,10000)])
print(json.dumps(dict(formal_steps=tested,three_radius_ratio="3/2",oscillatory_subsequences=3)))
