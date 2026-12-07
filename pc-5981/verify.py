"""PC-5981. Exact arithmetic, no network or dependencies. Use Python 3.10+."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O")

def near(x):
    # Enclose ln(x) with 1<=x<=2 by the atanh series. All terms are positive.
    assert 1<=x<=2
    u=(x-1)/(x+1)
    t=u
    s=Q(0)
    for i in range(18):
        s+=2*t/(2*i+1)
        t*=u*u
    return s,s+2*t/(37*(1-u*u))

@lru_cache(None)
def logbox(x):
    x=Q(x)
    assert x>0
    # Keep even the endpoints for the very large rational graph constants small.
    p=0
    while x<1:
        x*=2
        p-=1
    while x>=2:
        x/=2
        p+=1
    scale=10**16
    u=(x.numerator*scale)//x.denominator
    l=near(Q(u,scale))[0]
    h=near(Q(u+1,scale))[1]
    a,b=near(Q(2))
    return l+min(p*a,p*b),h+max(p*a,p*b)

def box(*terms):
    # A linear combination of logs.
    lo=hi=Q(0)
    for c,x in terms:
        a,b=logbox(x)
        lo+=min(c*a,c*b)
        hi+=max(c*a,c*b)
    assert lo<=hi and hi-lo<Q(1,10**12)
    return lo,hi

def constants():
    a=Q(1,320)
    L=Q(1,400)
    r=Q(1,64)
    u=Q(1,32)
    crit=Q(398**398,397**399)
    assert crit>L and a>L/(1+L)
    F=[(Q(1,798),2*(1+L)**399-1)]
    def g(x):
        return [(a,L/a),(a-x,1-a/x)]
    def f(x):
        return [(x,x)]+g(x)
    def neg(terms,fac=1):
        return [(-c*fac,x) for c,x in terms]
    assert box(*F)[1]<Q("0.001862")
    assert box(*g(r))[0]>Q("0.002091")
    assert box(*g(r),*neg(F))[0]>Q("0.000229")
    assert box(*F,*neg(f(u)),(-1,Q("1.114")))[1]<0
    assert box(*f(r),(-r,Q("0.01786")))[0]>0
    assert box((1,2*crit/Q("0.907")),*neg(f(r),1/r))[1]+Q(1,6)<0
    assert box((1,Q(3,4)/Q("0.887")))[1]+Q(1,6)<0
    assert box((Q(1,80),80),*f(r))[1]<0
    assert box((1,u),(-1,Q(3,4)))[1]+1<0
    assert 11*64>=410 and 11*32<=410
    print("Rational log enclosures: F < 0.001862, g(1/64) > 0.002091, gain > 0.000229.")
    print("Exponential base < 1.114, B(1/64) > 0.01786, squared-cost ratios per alpha < 0.887 and 0.907.")

def graph(n,b):
    adj=[0]*n
    for i,(v,w) in enumerate(combinations(range(n),2)):
        if b>>i&1:
            adj[v]|=1<<w
            adj[w]|=1<<v
    return adj

def check_one(adj,L):
    n=len(adj)
    full=(1<<n)-1
    independent=[]
    allowed={}
    for m in range(1<<n):
        blocked=0
        for i in range(n):
            if m>>i&1:
                blocked|=adj[i]
        if not blocked&m:
            independent.append(m)
            allowed[m]=full&~(m|blocked)
    maximal=[m for m in independent if not allowed[m]]
    alpha=max(t.bit_count() for t in maximal)
    weights=[L**s for s in range(n+1)]
    Z=sum(weights[m.bit_count()] for m in independent)
    assert sum((L+Q(s.bit_count(),n))**s.bit_count() for s in maximal)<=Z
    assert sum(Q(s.bit_count(),n)**s.bit_count() for s in maximal)<=1
    @lru_cache(None)
    def greedy(m):
        # The next vertex in a uniform permutation of still legal vertices is uniform.
        avail=allowed[m]
        if not avail:
            return {m:Q(1)}
        res={}
        size=avail.bit_count()
        while avail:
            flag=avail&-avail
            avail-=flag
            for target,prob in greedy(m|flag).items():
                res[target]=res.get(target,0)+prob/size
        assert sum(res.values())==1
        return res
    bysize=[{} for _ in range(alpha+1)]
    for m in independent:
        t=m.bit_count()
        for target,p in greedy(m).items():
            bysize[t][target]=bysize[t].get(target,0)+weights[t]*p
    tests=0
    for S in independent[1:]:
        t=S.bit_count()
        q=w=Q(0)
        for j in range(t,-1,-1):
            q+=sum(v for x,v in bysize[j].items() if x&S==S)
            w+=comb(t,j)*weights[j]*Q(t,n)**(t-j)
            assert q>=w
            tests+=1
        if all(m.bit_count()==t for m in maximal) and len(maximal)==Q(n,t)**t:
            assert q==w
    greedy.cache_clear()
    return tests

def graphs():
    count=tests=0
    for n in range(1,6):
        for b in range(1<<(n*(n-1)//2)):
            adj=graph(n,b)
            d=max(3,max(a.bit_count() for a in adj))
            for L in [Q(1,d+1),Q(1,400)]:
                tests+=check_one(adj,L)
            count+=1
    print("All",count,"labelled simple graphs on 1 to 5 vertices, two fugacities each.")
    print("Exact threshold and target inequalities:",tests)
    rng=Random(5981)
    cases=0
    for n in [6,7,8]:
        for i in range(20):
            adj=graph(n,rng.getrandbits(n*(n-1)//2))
            cases+=check_one(adj,Q(2,3))
    print("Additional checks on 60 seeded 6- to 8-vertex graphs:",cases)

def draw(adj,d,rng):
    # Exact heat-bath coupling from the past at activity 1/(d+1).
    n=len(adj)
    assert max(a.bit_count() for a in adj)<=d
    history=[]
    h=1
    while True:
        while len(history)<h:
            history.append((rng.randrange(n),rng.randrange(d+2)==0))
        known1,unknown=0,(1<<n)-1
        for v,attempt in reversed(history):
            bit=1<<v
            known1&=~bit
            unknown&=~bit
            if attempt and not (adj[v]&known1):
                if adj[v]&unknown:
                    unknown|=bit
                else:
                    known1|=bit
        if not unknown:
            return known1
        h*=2

def trial(adj,d,t,k,R,rng):
    ticks=0
    while ticks<R:
        m=draw(adj,d,rng)
        if not m:
            ticks+=1
        if m.bit_count()<k:
            continue
        order=list(range(len(adj)))
        rng.shuffle(order)
        for v in order:
            if not adj[v]&m:
                m|=1<<v
        if m.bit_count()>=t:
            return m
    return None

def demo():
    # A reproducible trace of a small run, not a statistical proof.
    rng=Random(5035981)
    n,d=8,3
    adj=[(1<<((i+1)%n))|(1<<((i-1)%n))|(1<<((i+4)%n)) for i in range(n)]
    best=0
    for t in range((n+d)//(d+1),n+1):
        k=(t+1)//2
        W=comb(t,k)*Q(1,d+1)**t
        R=4*(6*n).bit_length()*max(1,(W.denominator+W.numerator-1)//W.numerator)
        out=trial(adj,d,t,k,R,rng)
        if out is None:
            break
        if out.bit_count()>best.bit_count():
            best=out
    def legal(m):
        return all(not (m>>i&1 and adj[i]&m) for i in range(n))
    assert legal(best) and best.bit_count()==max(m.bit_count() for m in range(1<<n) if legal(m))
    print("Glauber sampler, threshold, local completion and stopping demo: optimum",best.bit_count())

if __name__=="__main__":
    constants()
    graphs()
    demo()
    print("PASS (finite checks and rational constants, with the general proof in proof.md)")
