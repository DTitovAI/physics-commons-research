from math import factorial
from collections import Counter
from fractions import Fraction as Q
def series(n=44):
    level=Counter({(0,0):1})
    a,b,c=Counter(),Counter(),Counter()
    for j in range(n+1):
        nxt=Counter()
        for (p,q),m in level.items():
            w=Q(m,factorial(j))
            a[p,q]+=w
            b[p,q]+=w*j/6
            c[p,q]+=w*j*(j-1)/36
            for x,y in ((1,0),(-1,1),(0,-1),(0,1),(1,-1),(-1,0)):
                if p+x>=0 and q+y>=0:nxt[p+x,q+y]+=m
        level=nxt
    return a,b,c
if __name__=='__main__':
    a,b,c=series()
    for i in range(11):
        for j in range(i//2+1):
            p,q=t=i-j,j
            dim=(p+1)*(q+1)*(i+2)//2
            lam=a[t]/a[0,0]/dim
            cas=Q(2*(p*p+p*q+q*q+3*i),3)
            print(t,*(round(float(v),6) for v in (b[t]/a[t],c[t]/a[t],lam,cas,(cas-13.5)/lam)))
