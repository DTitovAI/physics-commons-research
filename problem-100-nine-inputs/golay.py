"""Calibrate the threshold from Prakash, arXiv:2003.02717, equations 5.7-5.9.
Only integer and rational arithmetic. Coefficients increase in degree.
"""
from math import comb
from fractions import Fraction as Q
from functools import reduce
if not __debug__:raise SystemExit('enable assertions')
def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):r[i+j]+=u*v
    return r
def sign_on_interval(f):
    # (1+t)^d f(2t/(5+5t)) has strictly positive coefficients.
    d=len(f)-1
    for k in range(d+1):
        assert sum(f[i]*Q(2,5)**i*comb(d-i,k-i) for i in range(k+1))>0
p=[13365,-71280,181764,-283536,292710,-203280,92180,-24816,3021]
q=[2187,-16038,53460,-102465,121770,-86328,23628,18810,-25245,13750,-3960,495]
h=[-9,33,-31,15]
factors=[[3,-1],[1,-1],[3,-2],[6,-8,3],[9,-3,-9,11]]
assert [a-2*b for a,b in zip([0,0]+p+[0],q)]==reduce(mul,factors+[h])
for f in factors+[p,q]:sign_on_interval(f)
assert 62**2<4*45*33
lo,hi=Q('0.38715434647'),Q('0.38715434648')
def val(t):return sum(c*t**i for i,c in enumerate(h))
assert Q(1,3)<lo<hi<Q(2,5) and val(lo)<0<val(hi)
print('Golay threshold between 0.38715434647 and 0.38715434648')
