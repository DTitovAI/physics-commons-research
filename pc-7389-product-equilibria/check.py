from fractions import Fraction as Q
from itertools import product
from collections import Counter
# Reduction by finite flips. Coordinates of the linear map on a free square.
forms = [sum(1<<(i+j*3+k) for k in (0,1,3)) for j in range(2) for i in range(2)]
def parity(x): return bin(x).count('1')%2
outcomes = Counter(tuple(parity(s&f) for f in forms) for s in range(512))
def w(t): return 2**sum(t)*3**((t[0]==t[1])+(t[2]==t[3]))
Z=sum(n*w(t) for t,n in outcomes.items())
corr=Q(sum(n*w(t)*(-1)**(t[0]+t[1]) for t,n in outcomes.items()),Z)
assert len(outcomes)==16 and set(outcomes.values())=={32} and (Z,corr)==(11552,Q(11,19))
print('square',len(outcomes),32,Z,corr)
# Symmetric difference of translated sets. Check the defects and parity for two probes.
def mul(A,B):
    S=set()
    for i,j in A:
        for x,y in B: S.symmetric_difference_update({(i+x,j+y)})
    return S
F={(0,0),(1,0),(0,1)}
A={(-x,-y) for x,y in F}
m={(0,0)}
for n in range(1,8):
    # m = A^(2^n-1)
    m=mul(m,{(x*(1<<(n-1)),y*(1<<(n-1))) for x,y in A})
    assert len(m)==3**n
    D=mul(m,A)
    assert D=={(x*(1<<n),y*(1<<n)) for x,y in A}
    d0=max(min(max(abs(x-i),abs(y-j)) for i,j in D) for x,y in m)
    assert d0==2**(n-1)
    assert len(m&F)%2==1 and (0,0) in D
    print('triangle',2**n,len(m),len(D),'remote cost radius',d0)
# A stencil coupling successive planes. Test the pullback of plane signs
# and the two effective edge shapes.
F3={(0,0,0),(1,0,0),(0,0,1)}
for u,weight in [((1,0,0),4),((0,1,0),6)]:
    shape=F3 ^ {tuple(i+j for i,j in zip(u,v)) for v in F3}
    assert len(shape)==weight
    for signs in product([-1,1],repeat=5):
        def eta(z): return signs[(z-1)%5]
        for z in range(5):
            assert eta(z)**2*eta(z+1)==signs[z]
            value=1
            for a,b,c in shape: value*=eta(z+c)
            assert value==1
    print('interaction order',weight,'plane sign patterns',32)
# In Z^2 the larger finite windows have full row rank even though a
# periodic identification may remove it. Test many non-rectangular masks.
def rank(rows):
    pivots={}
    for row in rows:
        while row:
            j=row.bit_length()
            if j not in pivots:
                pivots[j]=row
                break
            row^=pivots[j]
    return len(pivots)
for mask in range(1,512):
    A={(x,y) for x in range(3) for y in range(3) if (mask>>(x+3*y))&1}
    assert rank(sum(1<<((i+x)+6*(j+y)) for x,y in A)
                for i,j in product(range(4),repeat=2))==16
    assert mul(A,A)=={(2*x,2*y) for x,y in A}
assert rank([(1<<x)^(1<<((x+1)%7)) for x in range(7)])==6
print('511 free-boundary masks checked, periodic difference rank 6 of 7')
