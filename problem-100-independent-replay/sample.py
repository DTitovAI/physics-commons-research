import random
from itertools import product
def weights(G):
    n=len(G)
    def wt(x):
        return sum(bool(i or sum(y*g for y,g in zip(x,row))%3) for i,row in zip(x,G))
    return [(-3)**(n-wt(x))*(-1)**n for x in product(range(3),repeat=n)]
def fourier(f):
    if len(f)==1:return [(f[0],0)]
    m=len(f)//3
    g=[fourier(f[k*m:k*m+m]) for k in range(3)]
    def twiddle(a,b,c):
        return (a[0]-b[1]+c[1]-c[0],a[1]+b[0]-b[1]-c[0])
    return ([(a[0]+b[0]+c[0],a[1]+b[1]+c[1]) for (a,b,c) in zip(*g)]
        +[twiddle(a,b,c) for a,b,c in zip(*g)]
        +[twiddle(a,c,b) for a,b,c in zip(*g)])
def trial(n,r):
    G=[[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            if random.random()<r:G[i][j]=G[j][i]=random.choice([1,2])
    p=weights(G)
    y=fourier(p)
    assert all(t==0 for _,t in y)
    w=[a for a,t in y]
    print('weights',r,min(w),max(w),w[0],sum(4*a<maxw for a in w for maxw in [mw]) if (mw:=max(w)) else None)
if __name__=='__main__':
    random.seed(100)
    for r in [0.67]*15+[0.4]*10+[0.25]*10:
        trial(9,r)
