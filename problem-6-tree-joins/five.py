"""Five-input sharpness and a finite check on the elementary six-site reduction."""
from itertools import product,combinations
from collections import Counter
def times(w,v):
    phase=0
    result=''
    for a,b in zip(w,v,strict=True):
        if a=='I':result+=b
        elif b=='I':result+=a
        elif a==b:result+='I'
        else:
            phase+=1 if a+b in ('XY','YZ','ZX') else -1
            result+=next(c for c in 'XYZ' if c not in (a,b))
    assert phase%2==0
    return result,1-phase%4
H=['XZZXI','IXZZX','XIXZZ','ZXIXZ']
for logical in 'IXYZ':
    s=Counter()
    for bits in product(range(2),repeat=4):
        u=logical*5
        v=1
        for h,b in zip(H,bits,strict=True):
            if b:u,j=times(u,h);v*=j
        s[5-u.count('I')]+=v
    assert s==({0:1,4:15} if logical=='I' else {3:-10,5:6})
    print(logical,dict(s))
for x in combinations(range(1,8),6):
    a,b,c,d,e,f=x
    assert a^b^c^d^e^f
print('all six-distinct nonzero kernel sets excluded')
