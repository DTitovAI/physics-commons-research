"""Exact diagnostics for PC-91656. Python 3.9+, standard library."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import comb, prod

def block():
    d={(0,):1}
    for t in range(2,8):
        v=defaultdict(int)
        shifts=[(z,3**(t-sum(z))) for z in product(range(2),repeat=t)]
        for a,count in d.items():
            base=(a[0],)+tuple(map(max,a,a[1:]))+(a[-1],)
            for z,w in shifts:
                v[tuple(x+y for x,y in zip(base,z))]+=w*count
        d=v
    assert sum(d.values())==4**27
    a=[sum(c*r.count(i) for r,c in d.items()) for i in range(7)]
    B=Fraction(sum(c*6**i for i,c in enumerate(a)),4**27)
    assert B==Fraction(3201527843343,1073741824) and B**100<6**447
    print("Six-row profile totals",a)
    print("Distinct profiles",len(d)," B =",B," B^100 < 6^447")

def pivots(A):
    base={}
    ps=[]
    for r in A[::-1]:
        while r and (r & -r) in base:
            r^=base[r & -r]
        if not r:
            return ()
        base[r & -r]=r
        ps.append((r & -r).bit_length()-1)
    return tuple(reversed(ps))

def flip(A,i,b):
    x,y=A[i:i+2]
    a,c=((y,x^y),(x^y,x),(y,x))[b]
    return A[:i]+(a,c)+A[i+2:]

def layers(n,start=0):
    return [list(range((start+t)%2,n-1,2)) for t in range(n)]

def trace(A):
    n=len(A)
    p=pivots(A)
    h=max(abs(i+j+1-n) for i,j in enumerate(p))
    r,t=[],[]
    mat=A
    for j,layer in enumerate(layers(n)):
        for i in layer:
            if p[i]<p[i+1]:
                r.append((j,i))
                mat=mat[:i+1]+(mat[i]^mat[i+1],)+mat[i+2:]
                p=p[:i]+(p[i+1],p[i])+p[i+2:]
                assert pivots(mat)==p and j<2*h
    assert p==tuple(range(n))[::-1]
    for layer in layers(n):
        for i in layer:
            assert p[i]>p[i+1]
            p=p[:i]+(p[i+1],p[i])+p[i+2:]
            choices=[b for b in (0,1) if pivots(flip(mat,i,b))==p]
            assert len(choices)==1
            b=choices[0]
            mat=flip(mat,i,b)
            t.append((i,b))
    assert pivots(mat)==tuple(range(n))
    back=mat
    for i,b in reversed(t):
        back=flip(back,i,1-b)
    for j,i in reversed(r):
        back=back[:i+1]+(back[i]^back[i+1],)+back[i+2:]
    assert back==A
    return tuple(r),tuple(t),mat

def flags(n):
    pop=Counter()
    rem=defaultdict(set)
    for A in product(range(1,1<<n),repeat=n):
        p=pivots(A)
        if not p:
            continue
        pop[p]+=1
        r,t,u=trace(A)
        assert u not in rem[r,t]
        rem[r,t].add(u)
    assert sum(pop.values())==prod(2**n-2**j for j in range(n))
    for p,v in pop.items():
        inv=sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        assert v==2**(comb(n,2)+inv)
    assert all(len(s)==2**comb(n,2) for s in rem.values())
    print("GL",n,"invertible inputs",sum(pop.values()),"fibres",len(rem))

def quadratic(n,x,y):
    b=lambda z,i:(z>>i)&1
    q=0
    for i in range(n):
        for j in range(i):
            q=2*q+((b(x,i)*b(y,j))^(b(x,j)*b(y,i)))
    return q

def phases(n):
    m=comb(n,2)
    cnt=0
    for start,kind in product(range(2),repeat=2):
        mats=set()
        gates=sum(layers(n,start),[])
        for bs in product((0,1),repeat=m):
            A=tuple(1<<i for i in range(n))
            q=[]
            for i,b in zip(gates,bs):
                x,y=A[i:i+2]
                q.append(quadratic(n,x,y))
                A=flip(A,i,b if kind else (0 if b else 2))
            assert len(pivots(q))==m
            if not kind:
                assert pivots(A[::-1])==tuple(range(n))
                mats.add(A)
            cnt+=1
        if not kind:
            assert len(mats)==2**m
    print("Crossing phase bases",n,cnt)

def schedules(n):
    count=0
    for flags0 in product(range(2),repeat=comb(n,2)):
        flags=iter(flags0)
        ends=[0]*n
        last={}
        for layer in layers(n):
            paths={}
            for i in layer:
                x=next(flags)
                finish=max(ends[i],ends[i+1])+2+x
                ends[i]=ends[i+1]=finish
                paths[i]=x+max(last.get(i-1,0),last.get(i+1,0))
            last=paths
        assert max(ends)==2*n+max(last.values())
        count+=1
    print("Wire schedules",n,count)

def gates():
    # Integer Hadamard matrices, keeping their common normalizing factor separate.
    for x,y in product(range(2),repeat=2):
        assert (x+y-(x^y))==2*x*y
        for a,b in product(range(2),repeat=2):
            z=sum((-1)**(y*c+a*(c^x)) for c in range(2) if b==x)
            assert z==2*(-1)**(x*y)*int((a,b)==(y,x))
    print("Local phase and swapped-CZ identities OK")

if __name__=="__main__":
    assert __debug__
    gates()
    for n in range(1,5):
        flags(n)
    for n in (3,4,5):
        phases(n)
    for n in (3,4,5,6):
        schedules(n)
    block()
