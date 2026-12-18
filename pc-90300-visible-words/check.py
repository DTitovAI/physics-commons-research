"""Finite checks, standard library, Python 3.9+, run with assertions enabled."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb,log,atanh,hypot
from random import Random

rng = Random(90300)

def pop(x):
    return bin(x).count("1")

def dot(x,y):
    return pop(x&y)&1

def sym(x,y):
    return dot(x,y)^((pop(x)&1)*(pop(y)&1))

def masks(n,w,offset=0):
    return [sum(1<<(i+offset) for i in word) for word in combinations(range(n),w)]

def pairs(n):
    return [a|b for a in masks(2*n,2) for b in masks(2*n,2,2*n)]

def count_test(rows,L,logical=None):
    # Integer bit strings for binary row elimination.
    piv={}
    support=0
    for i,m in enumerate(rows):
        t=sum(dot(m,v)<<j for j,v in enumerate(rows))
        while t:
            k=t.bit_length()-1
            if k not in piv:
                piv[k]=t
                support|=m
                break
            t ^= piv[k]
    rank=len(piv)
    assert rank%2==0 and pop(support)<=4*rank
    if logical is not None:
        assert rank<=2*logical
    bins={}
    for w in rows:
        bins.setdefault(w&support,[]).append(w^ (w&support))
    for trace,ts in bins.items():
        j=pop(trace)
        for x,y in combinations(ts,2):
            assert x!=y and dot(x,y)==(j&1)
        assert len(ts)<=[1+L+comb(L,2),L,L//2,1,1][j]
    u=min(L,4*rank)
    B=1+L+comb(L,2)+u*L+comb(u,2)*(L//2)+comb(u,3)+comb(u,4)
    assert len(rows)<=B
    return rank

f=masks(6,4)
hist={}
for mask in range(1<<len(f)):
    family=[v for i,v in enumerate(f) if (mask>>i)&1]
    r=count_test(family,6)
    hist[r]=max(len(family),hist.get(r,0))
print("All",2**len(f),"four-set families on six positions, maximum by rank:",sorted(hist.items()))
assert count_test(pairs(4),16)==12

def cosets(n,q):
    # Occupied edges on the first q modes of each side. Free labels use the rest.
    base=[(3<<(2*i))|(3<<(2*n+2*i)) for i in range(q)]
    spans=[0]
    for e in base:
        spans+=[v^e for v in spans]
    free=[a|b for a in masks(2*(n-q),2,2*q) for b in masks(2*(n-q),2,2*n+2*q)]
    assert len(free)==((n-q)*(2*(n-q)-1))**2
    assert len({g^v for g in free for v in spans})==len(free)*len(spans)
    return base,spans,free

def experiment(n,q,h):
    base,spans,free=cosets(n,q)
    # Start with commuting mode parities, then random symplectic transvections.
    checks=[3<<(2*i) for i in range(2*n-h)]
    for _ in range(rng.randrange(16)):
        v=rng.randrange(1,1<<(4*n))
        checks=[c^(v if sym(c,v) else 0) for c in checks]
    assert not any(sym(c,v) for c in checks for v in checks)
    def syndrome(x):
        return sum(sym(x,c)<<i for i,c in enumerate(checks))
    lookup={syndrome(s):s for s in spans}
    visible=[w for w in free if syndrome(w) in lookup]
    lifts=[w^lookup[syndrome(w)] for w in visible]
    assert all(syndrome(x)==0 for x in lifts)
    for i,j in combinations(range(len(lifts)),2):
        assert sym(lifts[i],lifts[j])==dot(visible[i],visible[j])
    count_test(visible,4*(n-q),h)
    return len(visible),sum(syndrome(w)!=0 for w in visible)

trials=[experiment(n,q,h) for n,q in [(4,2),(5,2),(6,3)]
        for h in range(5) for _ in range(20)]
assert sum(k for m,k in trials)>0
print("Branch tests:",len(trials),"including occupied-word lifts:",sum(k for m,k in trials))

# Check deletion terminal constant and the sign thresholds.
theta=F(3,8)
assert theta*theta/(2*(1-theta))==F(9,80)
assert F(1,128)+F(1,512)<F(1,8)**2 and F(1,128)-F(1,512)==F(3,512)
assert F(3,512)*171>1
for q in range(1,101):
    h=-2/3*log(2/3)-1/3*log(1/3)
    assert 2/3*log(3*(q+1))-h>=2/3*log(q+1)
# Upper protocol. The first 2n Majoranas (on either side) use n physical modes.
cases=0
for n in range(2,11):
    for k in range(4,2*n+1):
        size=k//4
        groups=[set(range(i,min(i+size,2*n))) for i in range(0,2*n,size)]
        assert sum(len(g) for g in groups)==2*n
        for w in pairs(n):
            touched={i//2 for i in range(4*n) if (w>>i)&1}
            chosen=[g for g in groups if g&touched]
            assert len(chosen)<=4 and len(set.union(*chosen))<=k
            cases+=1
print("Upper protocol word/memory checks:",cases)

# Standard Jordan-Wigner Majoranas in the occupation basis.
def apply(w,x):
    phase=1
    for j in range(w.bit_length()-1,-1,-1):
        if not (w>>j)&1:
            continue
        k=j//2
        if pop(x&((1<<k)-1))%2:
            phase=-phase
        if j%2:
            phase*=1j*(-1)**((x>>k)&1)
        x ^= 1<<k
    return x,phase
count=0
for r in range(2,10):
    Q=set([0]+masks(r,2)+masks(r,2,r))
    assert len(Q)==1+r*(r-1)
    for w in pairs(r):
        x,_=apply(w&((1<<(2*r))-1),0)
        y,p=apply(w,x)
        assert x in Q and y in Q and abs(p)==1
        assert apply(w,y)==(x,p.conjugate())
        count+=1
print("Unit compressed norm witnesses:",count)

# Verify the phase signs in the even generating polynomial on complex states.
for r in range(1,5):
    v=[complex(rng.gauss(0,1),rng.gauss(0,1)) for i in range(2**r)]
    length=sum(abs(z)**2 for z in v)
    A=[]
    for j in range(r+1):
        val=0
        for w in masks(2*r,2*j):
            z=0
            for x,amp in enumerate(v):
                y,phase=apply(w,x)
                z+=v[y].conjugate()*phase*amp/length
            assert abs(z*z*(-1)**j-abs(z)**2)<1e-10
            val+=abs(z)**2
        A.append(val)
    for t in (.1,.25,.65,1.0):
        assert sum(a*t**j for j,a in enumerate(A))<=(1+t)**r+1e-10
print("Even generating polynomial checks:",16)

def rel(x,y,dotprod):
    return .5*log((1-x*x)/(1-y*y))+x*atanh(x)-dotprod*atanh(y)/y

a=F(1,5)
assert all((a*s/theta)**2+(a*(1-s/theta))**2<1 for s in (1,-1))
a,t=float(a),float(theta)
def step(m):
    c,d=F(m*m-1,m*m+1),F(2*m,m*m+1)
    assert c*c+d*d==1
    C,S=float(c*c-d*d),float(2*c*d)
    y=hypot(C,t*S)
    drift=rel(a*C,a*y,-a*a*t*C*S)-rel(a,a,0)
    charge=rel(C,y,C*C)
    assert drift>charge>0
    return drift,charge
drift,charge=step(400)
assert 0.000148<drift<0.000149 and 0.000038<charge<0.000039
assert step(800)[0]/step(800)[1]>drift/charge
print("Single-edge memory drift and joint charge:",format(drift,'.10f'),format(charge,'.10f'))
