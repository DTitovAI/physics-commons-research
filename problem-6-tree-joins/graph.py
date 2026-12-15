"""Generate a separation example and certify the width by reachability."""
from random import Random
from functools import lru_cache
def example(n,seed):
    r=Random(seed)
    x=[r.randrange(1,8) for i in range(n)]
    y=[r.randrange(1,8) for i in range(n)]
    a=[0]*n
    for j in range(n):
        for i in range(j):
            b=r.randrange(2) if i//2==j//2 else (x[i]&y[j]).bit_count()%2
            a[j]|=b<<i
            a[i]|=b<<j
    return a
def verify(a):
    n=len(a)
    E=(1<<n)-1
    assert all(0<=a[i]<=E and not (a[i]>>i)&1 and all((a[i]>>j)&1==(a[j]>>i)&1 for j in range(n))for i in range(n))
    @lru_cache(None)
    def small(t):
        rest=E^t
        if t.bit_count()>n//2:return small(rest)
        b={}
        while t:
            u=t&-t;t-=u
            v=a[u.bit_length()-1]&rest
            while v:
                j=v.bit_length()
                if j in b:v^=b[j]
                else:
                    b[j]=v
                    if len(b)>3:return False
                    break
        return True
    assert all(small((1<<j)-1) for j in range(2,n,2))
    reach={0};counts=[]
    for j in range(n):
        reach={t|1<<i for t in reach for i in range(n) if not (t>>i)&1 and small(t|1<<i)}
        counts.append(len(reach))
        if not reach:return counts
    return None
if __name__=='__main__':
    for n in (17,19,21):
        for seed in range(100):
            a=example(n,seed);v=verify(a)
            if v:print(n,seed,a,v);raise SystemExit
