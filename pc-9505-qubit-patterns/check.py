"""Exact finite checks for PC-9505. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations,product

I=(Q(1),Q(0),Q(1))   # real symmetric two-by-two matrices
ZERO=(Q(0),)*3
def scale(s,A):
    return tuple(s*x for x in A)
def add(*args):
    return tuple(map(sum,zip(*args))) if args else ZERO
def trace(A,B):
    return A[0]*B[0]+2*A[1]*B[1]+A[2]*B[2]
def psd(A,strict=False):
    a,b,c=A
    return min(a,c,a*c-b*b)>0 if strict else min(a,c,a*c-b*b)>=0
def pair(m,j):
    d=m*m+j*j
    P=(Q(m*m,d),Q(m*j,d),Q(j*j,d))
    return P,add(I,scale(-1,P))

def geometry(m):
    n=2*(m-1)
    a=Q(1,m-1)
    delta=Q(1,16*m**3)
    K=16*m*m-1
    rays=sum((pair(m,j) for j in range(m)),())
    tests=[]
    total=0
    for P in rays:
        A=add(scale(a*(1-delta),P),scale(delta/n,I))
        assert psd(A,True) and trace(A,I)==a
        W=add(scale(K+1,P),scale(-K,I))
        tests.append(W)
        total+=trace(W,A)
    for i,j in combinations(range(2*m),2):
        assert 1-trace(rays[i],rays[j])>=Q(1,4*m*m)
        assert psd(scale(-1,add(tests[i],tests[j])))
    assert total==2+a

def families(n):
    # Include an event only when every immediate predecessor is present.
    parts=sorted((i for i in range(1,1<<n) if i&(i-1)),key=lambda i:bin(i).count("1"))
    lower={s:[s^b for b in bits(s)] for s in parts}
    F={0}|{1<<i for i in range(n)}
    def generate(k):
        if k==len(parts):
            yield frozenset(F)
            return
        s=parts[k]
        yield from generate(k+1)
        if all(t in F for t in lower[s]):
            F.add(s)
            yield from generate(k+1)
            F.remove(s)
    yield from generate(0)
def bits(mask):
    while mask:
        b=mask&-mask
        yield b
        mask-=b
def joint(S,missing,U,m):
    # Explicit noisy joint matrices on small cases, including corrections.
    a=Q(1,m-1)
    n=2*(m-1)
    delta=Q(1,16*m**3)
    slots=sorted(U)+list(range(m,m+m-1-len(U)))
    vs=list(bits(S))
    G={}
    for i in product(range(n),repeat=len(vs)):
        G[i]=scale(delta/n**len(vs),I)
    for j in slots:
        pp=pair(m,j) if j<m else (scale(Q(1,2),I),)*2
        for sig,P in enumerate(pp):
            route=[]
            for v in vs:
                own=sorted(missing[v])
                if j in own:
                    route.append([2*own.index(j)+sig])
                else:
                    p=len(own)+[t for t in slots if t not in own].index(j)
                    route.append([2*p,2*p+1])
            weight=a*(1-delta)
            for row in route:
                weight/=len(row)
            for i in product(*route):
                G[i]=add(G[i],scale(weight,P))
    z=delta/(2*n*len(vs))
    dx=[(z*(-1)**i,Q(0),-z*(-1)**i) for i in range(n)]
    for key in G:
        G[key]=add(G[key],scale(Q(1,n**(len(vs)-1)),add(*(dx[i] for i in key))))
        assert psd(G[key],True)
    assert add(*G.values())==I
    for t,v in enumerate(vs):
        own=sorted(missing[v])
        for i in range(n):
            P=pair(m,own[i//2])[i%2] if i//2<len(own) else scale(Q(1,2),I)
            marginal=add(*(A for key,A in G.items() if key[t]==i))
            assert marginal==add(scale(a*(1-delta),P),scale(delta/n,I),dx[i])

def exhaust(N):
    count=tests=0
    for F in families(N):
        count+=1
        faces=[s for s in F if all((s|b) not in F for b in bits(((1<<N)-1)^s))]
        m=len(faces)
        missing={v:{j for j,f in enumerate(faces) if not v&f} for v in bits((1<<N)-1)}
        for S in range(1<<N):
            tests+=1
            U=set().union(*(missing[v] for v in bits(S)))
            assert (S in F)==(len(U)<m)
            if S in F:
                for v in bits(S):
                    assert missing[v]<=U
                    assert len(U-missing[v])+(m-1-len(U))==m-1-len(missing[v])
                if m>1 and S and N<=3:
                    joint(S,missing,U,m)
            else:
                selected=[(next(v for v in bits(S) if j in missing[v]),j,s)
                          for j in range(m) for s in (0,1)]
                assert len(set(selected))==2*m
    assert count==[0,1,2,9,114,6894][N]
    print("Labels",N,"families",count,"subset checks",tests)
    return count,tests
if __name__=="__main__":
    for m in range(2,33):
        geometry(m)
    print("Exact projector separations, pair tests and noisy scores for m = 2 through 32.")
    totals=[exhaust(n) for n in range(1,6)]
    print("Totals:",sum(x for x,y in totals),"families,",sum(y for x,y in totals),"subsets.")
    print("Explicit corrected joint matrices checked through three labels for m >= 2.")
