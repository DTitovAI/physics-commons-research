"""Second cut replay. Self-contained, with a different grid, enclosures and search."""
from fractions import Fraction as F
from math import factorial,isqrt
from functools import lru_cache
from bisect import bisect_right
from itertools import accumulate
if not __debug__:
    raise RuntimeError("enable assertions")

def series(b,n):
    return sum(F((-1)**i,(2*i+1)*b**(2*i+1)) for i in range(n+1))
pl=16*series(5,11)-4*series(239,4)
ph=16*series(5,12)-4*series(239,3)
assert F('3.14159265')<pl<ph<F('3.14159266')
A=10**7
K=36
J=8*K
def cos(x,n):return sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(n+1))
@lru_cache(None)
def angle(i):
    # fold to the nearest pole in units of pi/J
    k=abs((i+J//2)%J-J//2)
    return max(0,int(A*cos(ph*k/J,11))),min(A,1+int(A*cos(pl*k/J,10)))
@lru_cache(None)
def angular(i,j):
    b=[angle(k) for k in range(i,j+1)]
    return min(x for x,y in b),max(y for x,y in b)
@lru_cache(None)
def multiplier(lo,hi):
    # exact rational prefactor squared, with endpoints in units of A
    def f(p,c,t):
        q=(A**2-t*t)
        return isqrt((p.numerator**2*(A+c)**2*A**6)//(4*p.denominator**2*q**3))
    V=[]
    for i in range(J):
        l,h=angular(i,i+1)
        a=lo*l//A
        b=hi*h//A+1
        V.append((a,b,f(pl,lo,a),1+f(ph,hi,b)))
    return V
neigh=[[j for j in range(8) if abs(j-i) in [3,4,5]] for i in range(8)]
def adj(v):
    return [v[i]+v[j]+v[k] for i,j,k in neigh]
def tables(c,d,x,y):
    a=[];b=[]
    for j,(l,h,m,M) in enumerate(multiplier(c,d)):
        u,v=angular(j-y,j+1-x)
        a.append(max(0,m*max(0,u-h)//A-A//100))
        b.append(max(0,2*A-1-M*max(0,v-l)//A-A//100))
    def tab(t):
        g=[sorted(3*K*e for e in t[i:i+K]) for i in range(0,J,K)]
        return g,[list(accumulate(e,initial=0)) for e in g]
    return tab(a),tab(b)
def verify(c,d,x,y):
    (v,V),(b,B)=tables(c,d,x,y)
    # McCormick lower bound. For l<=z<=h, z_i z_j <=
    # h_i z_j + l_j z_i - h_i l_j. Use both orientations equally.
    def lower(t,T,l,h):
        p,q=adj(l),adj(h)
        r=0
        for i in range(8):
            if h[i] and q[i]:
                slope=A*(p[i]+q[i])
                j=max(l[i],min(h[i],bisect_right(t[i],slope)))
                r+=T[i][j]-slope*j+A*h[i]*p[i]
        return r>=0
    def rec(l,h):
        for it in range(5):
            old=(l,h)
            l=[max(k,K-bisect_right(row,2*A*(3*K-t))) for k,row,t in zip(l,b,adj(l))]
            h=[min(k,bisect_right(row,2*A*t)) for k,row,t in zip(h,v,adj(h))]
            if any(i>j for i,j in zip(l,h)):return True
            if old==(l,h):break
        if lower(v,V,l,h) or lower(b,B,[K-i for i in h],[K-i for i in l]):return True
        j=max(range(8),key=lambda a:(h[a]-l[a],a))
        if h[j]-l[j]<=1:return False
        a,bh=l[:],h[:]
        a[j]=bh[j]=(l[j]+h[j]+1)//2
        return rec(a,h) and rec(l,bh)
    return rec([0]*8,[K]*8)
def allboxes(c,d,x,y):
    if verify(c,d,x,y):return 1
    if y-x>1 and 2*A*(y-x)>J*(d-c):
        t=(x+y)//2
        return allboxes(c,d,x,t)+allboxes(c,d,t,y)
    assert d-c>1000
    t=(c+d)//2
    return allboxes(c,t,x,y)+allboxes(t,d,x,y)
if __name__=='__main__':
    # independent parameter partition
    count=sum(allboxes(i*A//50,(i+1)*A//50,0,J//2) for i in range(13))
    print('Second cut replay passed with',K,'cells per sector and',count,'terminal parameter boxes.')
