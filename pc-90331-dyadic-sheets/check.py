"""Independent finite tests for PC-90331 with integer arithmetic."""
from collections import Counter
from itertools import product
from random import Random

def order(n):
    N=n**4
    for x,y in product(range(n),repeat=2):
        a=(x>0)+(y>0)
        b=(x==n-1)+(y==n-1)
        def label(c,u,v):
            return c*N+x+n*y+n*n*(u%n)+n**3*(v%n)
        if a==b:
            for v,j in product(range(n),repeat=2):
                yield label(1,j-v,v)
                yield label(0,j-v,v)
        elif a==2 and b==0:
            for c,v,u in product((1,0),range(n),range(n)):
                yield label(c,u,v)
        else:
            assert (a,b) in [(1,0),(2,1)]
            rows=list(product(range(n),(1,0),range(n)))
            if a==1:
                for v,c,u in rows:
                    yield label(c,u,v)
            else:
                for v,c,u in reversed(rows):
                    yield label(1-c,-u,-v)

def shift(x,n,k):
    w=n**k
    return x+w if x//w%n<n-1 else x-w*(n-1)

def count_order(n):
    N=n**4
    pos=[-1]*(2*N)
    for i,x in enumerate(order(n)):
        assert 0<=x<2*N and pos[x]==-1
        pos[x]=i
    assert min(pos)==0
    deg=[0]*(2*N)
    for x in range(N):
        for y in [x]+[shift(x,n,k) for k in range(4)]:
            j=y+N
            deg[x if pos[x]>pos[j] else j]+=1
    lo=sum(max(0,2-i) for i in deg)
    hi=sum(max(0,i-3) for i in deg)
    assert lo==hi==3*n*n-4*n+3
    assert sum(deg)==5*N
    print('order n',n,'histogram',*(deg.count(i) for i in range(6)),
          'loss',lo,'exponent',2*N-lo)

def rank(rows):
    piv={}
    for x in rows:
        while x:
            k=x.bit_length()
            old=piv.get(k)
            if old is None:
                piv[k]=x
                break
            x^=old
    return len(piv)

def add(a,b):
    return tuple(x^y for x,y in zip(a,b))

def mul(a,b):
    out=[]
    for x in b:
        v=0
        for j,y in enumerate(a):
            if (x>>j)&1:
                v^=y
        out.append(v)
    return tuple(out)

def ok(a,b):
    s=len(a)
    eye=tuple(1<<i for i in range(s))
    return all(rank(x)==s for x in [a,b,add(eye,a),add(eye,b),add(a,b)])

def loss(n,a,b):
    # Rows of the original translated equations, not powers of differences.
    assert ok(a,b)
    s=len(a)
    N=n**4
    eye=tuple(1<<i for i in range(s))
    def rows():
        for x in range(N):
            w=shift(x,n,0)
            for i,t in enumerate([eye,a,b],1):
                v=shift(x,n,i)
                for j in range(s):
                    yrow=sum(((col>>j)&1)<<(s+l) for l,col in enumerate(t))
                    urow=1<<j
                    yield (urow<<(2*s*x))^(yrow<<(2*s*w))^((urow^yrow)<<(2*s*v))
    return 2*s*N-rank(rows())

def test(n,a,b):
    r=rank(add(mul(a,b),mul(b,a)))
    delta=int(n%3==2)
    slack=(2*n*n-delta)*len(a)-loss(n,a,b)
    bound=(2*n*n-10*n+13-delta)*r if n>=4 else 0
    assert slack>=bound,(n,r,slack,bound)
    if r==0 or n==4:
        assert slack==bound
    return r,slack,bound

def check_binary():
    cases=[((2,3),(3,1)),((2,4,3),(4,3,6)),((3,5,2),(6,4,1)),
           ((2,3,9,14),(3,1,12,4))]
    # The final example has a non-semisimple multiplication matrix.
    for j,(a,b) in enumerate(cases):
        for n in (2,4,8):
            print('binary case',j,'n',n,'r, observed penalty, guarantee',*test(n,a,b))
    rng=Random(724)
    seen=Counter()
    for s in [3,4,5]:
        count=0
        while count<8:
            a,b=[tuple(rng.randrange(1,1<<s) for _ in range(s)) for _ in range(2)]
            if not ok(a,b):
                continue
            seen[s,test(4,a,b)[0]]+=1
            count+=1
    print('additional n=4 tests by (s,r)',sorted(seen.items()))

def check_odd():
    # Scalar Fourier equations over F_17, which contains the 16th roots.
    for n in [2,4,8,16]:
        roots=[x for x in range(17) if pow(x,n,17)==1]
        assert len(roots)==n
        dim=0
        for a,b,c,d in product(roots,repeat=4):
            rows=[((w-1)%17,(w-a)*t%17) for t,w in enumerate([b,c,d],1)]
            v=next((q for q in rows if q!=(0,0)),None)
            if v is None:
                dim+=2
            elif all((v[0]*q[1]-v[1]*q[0])%17==0 for q in rows):
                dim+=1
        assert dim<=n*n+2*n-1
        print('odd p=17 n',n,'characters nullity',dim,'cap',n*n+2*n-1)

def outer(n):
    # Check the potential increment on every possible prefix set.
    size=n*n
    adj=[]
    for i in range(size):
        x,y=divmod(i,n)
        adj.append(tuple((u%n)*n+(v%n) for u,v in
                         [(x-1,y),(x+1,y),(x,y-1),(x,y+1)]))
    def phi(mask):
        value=0
        while mask:
            first=(mask&-mask).bit_length()-1
            mask^=1<<first
            queue=[first]
            xs,ys=set(),set()
            for i in queue:
                x,y=divmod(i,n)
                xs.add(x)
                ys.add(y)
                for k in adj[i]:
                    if (mask>>k)&1:
                        mask^=1<<k
                        queue.append(k)
            value+=min(n-1,len(xs))+min(n-1,len(ys))
        return value
    pot=[phi(m) for m in range(1<<size)]
    cost=[0]+[10**6]*((1<<size)-1)
    for mask,v in enumerate(pot):
        for i,row in enumerate(adj):
            if (mask>>i)&1:
                continue
            left,right,up,down=[(mask>>k)&1 for k in row]
            a,b=left+up,right+down
            j=a+b
            nxt=mask|(1<<i)
            assert pot[nxt]-v<=max(0,2-j)
            assert (left+right==0)+(up+down==0)<=max(0,2-j)+(a==b==1)
            price=[n*n+1,n,2*(a==b==1),n,n*n+1][j]
            cost[nxt]=min(cost[nxt],cost[mask]+price)
    assert pot[-1]==2*(n-1)
    assert cost[-1]==6*n*n-8*n+6
    print('outer n',n,'prefix sets',len(pot),'minimum certified cost',cost[-1])

if __name__=='__main__':
    assert __debug__
    for n in (2,3,4,5,8,16,24):
        count_order(n)
    check_binary()
    check_odd()
    for n in (2,3,4):
        outer(n)
