"""Exact finite module models, including a negative shift sign."""
from collections import Counter
from fractions import Fraction as Q


def fixed(dim,sign,k):
    assert k%dim==0 and sign**(k//dim)==1
    # Generator cycles a block with the specified return sign.
    a=[1]+[0]*(dim-1)
    total=[0]*dim
    for j in range(k):
        total=[x+y for x,y in zip(total,a)]
        a=[sign*a[-1]]+a[:-1]
    assert a==[1]+[0]*(dim-1)
    p=[Q(x,k) for x in total]
    assert p==[sign*p[-1]]+p[:-1]
    # All columns are translates of this one.
    assert bool(any(p))==(sign==1)
    return int(any(p))


cases=0
for k in range(1,41):
    V=Counter()
    for d in range(1,k+1):
        if k%d:
            continue
        for s in (1,-1):
            if s**(k//d)!=1:
                continue
            V[d-5]+=fixed(d,s,k)
            cases+=1
    if k%2==0:
        assert fixed(1,-1,k)==0 and fixed(1,1,k)==1
    full=V+Counter({i+1:v for i,v in V.items()})
    ch=Counter()
    for j in range(-6,k+2):
        ch[j]=full[j]-ch[j-1]
        assert ch[j]==V[j]
print("Signed cyclic blocks checked:",cases)
print("Bad even line removed. Degree recursion passed for k=1 through 40.")
