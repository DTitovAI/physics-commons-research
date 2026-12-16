"""Small independent diagnostics. Python standard library. No external data."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations, groupby
from math import comb, factorial, cos, sin, ceil
if not __debug__:
    raise RuntimeError("Assertions required")

# One directed tape. Bit sites have exactly two values and seven statuses.
def successors(side, m):
    home, tape = side
    if home == "ready":
        return
    a = list(tape)
    if home == "launch":
        status, bit = a[0]
        assert status in "um"
        a[0] = ("s" if status=="m" else "c",bit)
        yield "away", tuple(a)
        return
    pos = [i for i,(z,b) in enumerate(a) if z not in "um"]
    assert len(pos)==1
    i = pos[0]
    z,v = a[i]
    first,last = i%m==0,(i+1)%m==0
    def change(ch,b=v):
        w=a[:]
        w[i]=ch,b
        return "away",tuple(w)
    def move(old,new,step,b=v):
        w=a[:]
        w[i]=old,b
        j=i+step
        w[j]=new,w[j][1]
        return "away",tuple(w)
    if z=="s":
        if i+1<len(a):
            yield move("m","s" if a[i+1][0]=="m" else "c",1)
    elif z=="c":
        if first:
            yield change("f")
        if v==0:
            yield change("l",1)
        elif not last:
            yield move("u","c",1,0)
    elif z=="l":
        yield change("c") if first else move("u","l",-1)
    elif z=="f":
        yield change("b") if last else move("m","f",1)
    elif z=="b":
        if i==0:
            yield "ready",(("m",v),)+tuple(a[1:])
        else:
            yield move("m","b",-1)
    else:
        raise AssertionError

def round_lengths(K,m,j):
    a=("launch",(("m",0),)*((j-1)*m)+(("u",0),)*((K-j+1)*m))
    todo=[(a,0)]
    out={}
    while todo:
        s,k=todo.pop()
        if s[0]=="ready":
            bits=s[1][(j-1)*m:j*m]
            val=sum(b<<i for i,(_,b) in enumerate(bits))
            assert val not in out
            out[val]=k
        else:
            todo.extend((b,k+1) for b in successors(s,m))
    lengths=[out[v] for v in range(2**m)]
    assert all(a<b for a,b in zip(lengths,lengths[1:]))
    assert max(lengths)<=12*K*m
    return lengths

def directed(K,m):
    # Multiply the directed adjacency matrix on pairs of heads,
    # accumulating Taylor coefficients, without using launch-time integrals.
    a=("ready",(("u",0),)*(K*m))
    hist=Counter({(a,a):1})
    B=defaultdict(F)
    deg=0
    while hist:
        nxt=Counter()
        for (s,t),cnt in hist.items():
            if s[0]==t[0]=="ready":
                if all(z=="m" for z,v in s[1]+t[1]):
                    key=tuple(tuple(sum(b<<i for i,(z,b) in
                       enumerate(w[1][j*m:j*m+m])) for j in range(K)) for w in (s,t))
                    B[key]+=F(cnt,factorial(deg))
                else:
                    nxt[(("launch",s[1]),("launch",t[1]))]+=cnt
            else:
                for a in successors(s,m):
                    nxt[(a,t)]+=cnt
                for a in successors(t,m):
                    nxt[(s,a)]+=cnt
        hist=nxt
        deg+=1
        assert deg<1000
    words=list(product(range(2**m),repeat=K))
    l=[round_lengths(K,m,j+1) for j in range(K)]
    for x,y in product(words,repeat=2):
        count=1
        d=K
        for j in range(K):
            r,s=l[j][x[j]],l[j][y[j]]
            count*=comb(r+s,r)
            d+=r+s
        assert B[x,y]==F(count,factorial(d))
    # Sylvester test by positive exact elimination.
    A=[[B[x,y] for y in words] for x in words]
    for j in range(len(A)):
        assert A[j][j]>0
        for i in range(j+1,len(A)):
            u=A[i][j]/A[j][j]
            for k in range(j,len(A)):
                A[i][k]-=u*A[j][k]
    print("tape K,m",K,m,"Gram entries",len(B),"positive pivots",len(A))

def interpolation():
    # Noncommuting 2 by 2 test with exact complex scalars. Use Q(i) via
    # pairs, and interpolate each degree of the exponential separately.
    def add(a,b):
        return (a[0]+b[0],a[1]+b[1])
    def mul(a,b):
        r,s=a
        u,v=b
        return (r*u-s*v,r*v+s*u)
    one,zero,neg_i=(F(1),F(0)),(F(0),F(0)),(F(0),F(-1))
    T=[[0,1,1],[0,0,2],[0,0,0]]
    def state(z,q):
        z=mul(z,(F(0),F(1)))
        A=[[add((F(a-T[j][i],2),F(0)),mul((F(a+T[j][i],2),F(0)),z))
                   for j,a in enumerate(row)] for i,row in enumerate(T)]
        v=[zero,zero,one]
        total=v
        for k in range(1,q+1):
            v=[mul((F(1,k),F(0)),reduce(add,[mul(x,y) for x,y in zip(row,v)],zero)) for row in A]
            total=list(map(add,total,v))
        return total
    from functools import reduce
    for q in range(2,17):
        nodes=[F(2*j-q,q) for j in range(q+1)]
        total=[zero]*3
        for i,r in enumerate(nodes):
            l=one
            for j,s in enumerate(nodes):
                if j!=i:
                    l=mul(l,(-s/(r-s),F(-1)/(r-s)))
            total=list(map(add,total,[mul(l,v) for v in state((r,F(0)),q)]))
        assert total==state(neg_i,q)==[(2,0),(2,0),(1,0)]
    print("Hermitian interpolation recovered directed action, orders 2..16")

def hilbert(L):
    for i,j in product(range(L+1),repeat=2):
        val=sum(F((-1)**(k+j)*(k+j+1)*comb(L+k+1,L-j)*comb(L+j+1,L-k)
                  *comb(k+j,k)**2,i+k+1) for k in range(L+1))
        assert val==int(i==j)

# Dyadic records. Use a separated grid, at most one event per time globally.
def records(hist,B):
    per=[]
    for e in range(4):
        other=[p for p,i in enumerate(hist) if abs(i-e)<=1]
        entries=[]
        for x in other:
            if hist[x]!=e:
                continue
            width=B
            while sum(z//width==x//width for z in other)>1:
                width//=2
            a=x//width*width
            flags=tuple(width<B and any(hist[z]==f and z//(2*width)==x//(2*width)
                        for z in other) for f in (e-1,e+1))
            entries.append((a,width,flags))
        per.append(tuple(entries))
    return tuple(per)

def check_records():
    # Test rectangle property under sampled splices at a selected record.
    grid=8
    rec=set()
    for size in range(6):
        for ts in combinations(range(grid),size):
            for bonds in product(range(4),repeat=size):
                h=[100]*grid
                for j,e in zip(ts,bonds):
                    h[j]=e
                a=records(h,grid)
                rec.add(a)
                for e in range(3):
                    for x,l,f in a[e]:
                        for y,r,g in a[e+1]:
                            assert x+l<=y or y+r<=x
    def compatible(a):
        for e,entries in enumerate(a):
            for x,w,flags in entries:
                parent=lambda y:y//(2*w)==x//(2*w)
                for j,f in enumerate((e-1,e+1)):
                    ns=a[f] if 0<=f<4 else ()
                    if not all(x+w<=y or y+v<=x for y,v,z in ns):
                        return False
                    if flags[j]!=(w<grid and any(parent(y) for y,v,z in ns)):
                        return False
                if w<grid and not any(flags) and not any(parent(y) and x!=y for y,v,z in entries):
                    return False
        return True
    assert all(compatible(a) for a in rec)
    def cost(letters):
        return sum(1+grid.bit_length()-w.bit_length() for x,w,f in letters)
    groups=defaultdict(lambda:[set(),set()])
    bad=defaultdict(set)
    for a in rec:
        selected=next((j for j in (1,2) if cost(a[j])<=4),None)
        if selected is None:
            continue
        l,r=groups[selected,a[selected]]
        l.add(a[:selected])
        r.add(a[selected+1:])
        # Deliberately forget the witness flags.
        bad[selected,tuple((x,w) for x,w,f in a[selected])].add(a)
    cnt=0
    for (j,entry),(left,right) in groups.items():
        # Interior tests are local. Only boundary triples need retesting.
        for l,r in product(sorted(left)[:25],sorted(right)[:25]):
            assert compatible(l+(entry,)+r)
            cnt+=1
    flaw=False
    for (j,k),samples in sorted(bad.items()):
        samples=sorted(samples)
        for a,b in product(samples[:12]+samples[-12:],repeat=2):
            # Even allowing the flags to be recomputed, the splice may
            # require a nonexistent parent witness.
            cells=a[:j+1]+b[j+1:]
            if any(w<grid and not any(y//(2*w)==x//(2*w) and (edge!=j or y!=x)
                         for edge in (j-1,j,j+1) for y,v,z in cells[edge])
                   for x,w,f in cells[j]):
                assert not compatible(cells)
                flaw=True
                break
        if flaw:
            break
    assert flaw
    print("time records",len(rec),"splices tested",cnt,"omitted-flag control rejected",flaw)

def rotate(vector,i,j,h):
    c,s=cos(h),sin(h)
    vector[i],vector[j]=c*vector[i]-s*vector[j],s*vector[i]+c*vector[j]

def driven(m,d):
    # Simulate local one-side rotations, independently form launch derivative.
    # Here R=1 and each digit has d values. Little-endian tape.
    h=0.32
    words=list(product(range(d),repeat=m-1))
    vecs=[]
    for w in words:
        v=[0.]*(d**m)
        v[1]=1.
        for j,a in enumerate(w):
            for i in range(len(v)):
                if (i//d**j)%(d*d)==1:
                    rotate(v,i,i+(a+d-1)*d**j,h)
        vecs.append(v)
    err=0.
    for k in range(m):
        vals=range(d**k,2*d**k)
        lam=d**(m-1-k)*sin(h)**(2*k)*cos(h)**(2*int(k<m-1))
        for i,j in product(vals,repeat=2):
            err=max(err,abs(sum(v[i]*v[j] for v in vecs)-lam*(i==j)))
    assert err<1e-11
    print("prefix derivative m,d",m,d,"max abs error",format(err,".2e"))

if __name__=="__main__":
    for k in range(2,32):
        m=k.bit_length()-1
        for j in range(1,k+1):
            round_lengths(k,m,j)
    print("counter monotone lengths verified for K=2..31")
    for K,m in ((2,1),(3,1),(2,2),(4,1)):
        directed(K,m)
    for L in range(16):
        hilbert(L)
    print("Hilbert inverse verified for matrix sizes 1..16")
    interpolation()
    check_records()
    for m,d in ((6,2),(5,3)):
        driven(m,d)
