from fractions import Fraction as F
from collections import Counter
from math import factorial
def char_series(n=50):
    d=Counter({(0,0):1})
    sums=Counter()
    sums1=Counter()
    for i in range(n+1):
        nex=Counter()
        for (p,q),a in d.items():
            b=F(a,factorial(i))
            sums[p,q]+=b
            sums1[p,q]+=b*i
            for j,k in ((1,0),(-1,1),(0,-1),(0,1),(1,-1),(-1,0)):
                if p+j>=0 and q+k>=0:nex[p+j,q+k]+=a
        d=nex
    return sums,sums1
if __name__=='__main__':
    a,b=char_series()
    for x in [(0,0),(1,0),(2,0),(1,1),(2,1),(3,0),(3,3)]:print(x,float(a[x]),float(b[x]/(6*a[x])))
