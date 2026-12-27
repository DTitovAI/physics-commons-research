"""Exact examples for derivative scale, distortion and equal-depth gaps in Sections 2 and 5."""
from itertools import product
from fractions import Fraction as F
from math import prod
assert __debug__
digits=(-3,-2,-1,1,2,3)
for w in (F(201,100),F(5,2),F(4)):
    total=0
    for m in range(1,5):
        intervals=[]
        for u in product(digits,repeat=m):
            a,b,c,d=1,0,0,1
            for n in u:
                # Left composition implements substitution by the next digit.
                a,b,c,d=-c,-d,a+n*w*c,b+n*w*d
            assert a*d-b*c==1 and abs(d)>abs(c)
            l=(b-a)/(d-c)
            r=(b+a)/(d+c)
            assert -1<l<r<1
            minimum=1/(abs(d)+abs(c))**2
            maximum=1/(abs(d)-abs(c))**2
            P=prod(map(abs,u))
            assert 1/((1+w)**(2*m)*P*P)<=minimum<=maximum<=F(1,P*P)
            assert maximum<=1/(w-1)**(2*m)
            assert minimum>=((w-2)/w)**2*maximum
            intervals.append((l,r,maximum))
        intervals.sort()
        # Conservative finite-test threshold only.
        gap_ratio=(w-2)**3/(100*(w+1)**4)
        for (_,r,M),(l,_,N) in zip(intervals,intervals[1:]):
            assert l-r>=gap_ratio*max(M,N)
        total+=len(intervals)
    print('w =',w,'verified',total,'intervals and all consecutive equal-depth gaps')
