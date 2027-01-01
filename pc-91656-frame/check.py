"""Binary checks for the two-window construction. Python 3, no packages."""
from itertools import product
from random import Random

assert __debug__
rng=Random(91656)

def piv(M):
    ans=[]
    D={}
    for v in reversed(M):
        while v:
            b=(v & -v).bit_length()-1
            if b not in D:
                D[b]=v
                ans.append(b)
                break
            v ^= D[b]
        if not v:
            return None
    return ans[::-1]

def independent(L):
    D={}
    for x in L:
        while x:
            i=x.bit_length()
            if i not in D:
                D[i]=x
                break
            x^=D[i]
        if not x:
            return False
    return True

def wedge(x,y,n):
    # store both triangular halves
    return sum(((((x>>j)&1)*y)^(((y>>j)&1)*x))<<(j*n) for j in range(n))

def blocks(p):
    start=0
    mx=-1
    for i,v in enumerate(p):
        mx=max(mx,v)
        if mx==i:
            m=i+1-start
            h=max(abs(p[j]-j) for j in range(start,i+1))
            yield start,m,min(m,2*h)
            start=i+1

def jobs(n,groups):
    b=max([0]+[l-a-1 for a,m,l in groups if (a,m)!=(0,2)])
    stop=2*n+2*b
    left=[]
    right=[]
    for a,m,l in groups:
        if not l:continue
        if a==0 and m==2:
            right.append((stop-1,0))
            continue
        d=a+b
        r=min(l,(d+1)//2)
        for row in range(l):
            # row r-1 avoids the first edge when d odd, row r when d even
            miss=int((row-(r-1 if d%2 else r))%2==0)
            first=a+miss
            time=(1+2*row if row<r else stop+1-2*(l-row))
            for j in range(first,a+m-1,2):
                (left if row<r else right).append((time,j))
    busy=set()
    def reserve(t,e):
        assert 1<=t<=stop
        for x in (e,e+1):
            assert (t,x) not in busy
            busy.add((t,x))
    for t,j in left+right:
        reserve(t,j)
        reserve(t+1,j)
    for k in range(n-1):
        for j in range(n-1-k):
            reserve(2+b+j+2*k,j)
            for t,e in left:
                if abs(e-j)<=1:assert t+1<2+b+j+2*k
            for t,e in right:
                if abs(e-j)<=1:assert t>2+b+j+2*k
    return left,right,b

def test(M,window,parts=None):
    M=list(M)
    n=len(M)
    order=piv(M)
    assert order is not None
    V=[1<<i for i in range(n)]
    forms=[]
    swaps=0
    def compare(j,core):
        nonlocal swaps
        a,b=M[j:j+2]
        u,v=V[j:j+2]
        if core:
            forms.append(wedge(u,v,n))
        if core and window or order[j]<order[j+1]:
            if core:
                M[j]=a^b
                V[j]=u^v
            return
        swaps+=1
        order[j],order[j+1]=order[j+1],order[j]
        M[j:j+2]=[b,a^b]
        if piv(M)==order:
            V[j:j+2]=[v,u^v]
        else:
            M[j:j+2]=[a^b,a]
            V[j:j+2]=[u^v,u]
            assert piv(M)==order
    inv=sum(x>y for i,x in enumerate(order)for y in order[i+1:])
    L,R,b=jobs(n,list(blocks(order)) if parts is None else parts) if window else ([],[],0)
    for t,j in L:compare(j,False)
    for k in range(n-1):
        for j in range(n-1-k):compare(j,True)
    assert piv(M)==order
    for t,j in R:compare(j,False)
    assert order==list(range(n)) and swaps==inv
    assert all(x%(2<<i)==1<<i for i,x in enumerate(M))
    assert len(forms)==n*(n-1)//2 and independent(forms)
    return b

def family(n):
    if n==0:return []
    return family(n//2)+[(n//2,n-n//2)]

def generate(p):
    # Make a matrix with pivot permutation p, randomizing on both sides.
    M=[1<<x for x in p]
    for i in range(len(p)):
        for j in range(i+1,len(p)):
            if rng.randrange(2):M[i]^=M[j]
            if rng.randrange(2):
                M=[x^(((x>>i)&1)<<j) for x in M]
    assert piv(M)==p
    return M

def test_reverse(n):
    U=[(1<<i) | ((rng.getrandbits(n)>>(i+1))<<(i+1)) for i in range(n)]
    # Set each addition in increasing order of interval size.
    bits=set()
    def simulate():
        rows=[1<<i for i in range(n)]
        path=list(range(n))
        forms=[]
        for k in range(n):
            for i in range(k%2,n-1,2):
                a,b=path[i:i+2]
                assert a<b
                forms.append(wedge(rows[a],rows[b],n))
                if (a,b) in bits:rows[a]^=rows[b]
                path[i:i+2]=[b,a]
        assert path==list(reversed(range(n)))
        return rows,forms
    for interval in range(1,n):
        rows,_=simulate()
        for i in range(n-interval):
            j=i+interval
            if ((U[i]^rows[i])>>j)&1:bits.add((i,j))
    rows,forms=simulate()
    assert rows==U and independent(forms)
    assert len(forms)==n*(n-1)//2

for n in range(2,5):
    count=qualified=0
    for M in product(range(1,1<<n),repeat=n):
        if piv(M) is None:continue
        test(M,False)
        qualified+=int(test(M,True)==0)
        count+=1
    assert count==[0,0,6,168,20160][n]
    print("n, all invertible, zero-penalty block test:",n,count,qualified)

cases=0
for n in range(2,26):
    test_reverse(n)
    for rep in range(12):
        p=list(range(n))
        groups=[]
        for a,m in family(n):
            seg=p[a:a+m]
            rng.shuffle(seg)
            p[a:a+m]=seg
            groups.append((a,m,min(m,2*max(abs(p[i]-i) for i in range(a,a+m)))))
        assert test(generate(p),True,groups)==0
        rng.shuffle(p)
        M=generate(p)
        test(M,False)
        test(M,True,[(0,n,min(n,2*max(abs(i-x) for i,x in enumerate(p))))])
        cases+=2
print("larger and small seeded instances:",cases)
for a in range(0,34):
    for m in range(2,35):
        # Deliberately charge all m rows even when some are empty.
        L,R,b=jobs(a+m,[(a,m,m)])
        labels=list(range(a))+list(range(a+m-1,a-1,-1))
        for t,j in L+R:
            if labels[j]>labels[j+1]:
                labels[j],labels[j+1]=labels[j+1],labels[j]
        assert labels==list(range(a+m))
print("full-row slot tests:",34*33)

