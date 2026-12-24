"""Finite sanity checks. No data files or nonstandard packages required."""
from fractions import Fraction as F
from collections import Counter
from itertools import product, combinations
from math import log, exp, log1p, hypot

def entropy(ps):
    return -sum(float(p)*log(p) for p in ps if p>0)

perms=((0,1,2),(1,0,2),(2,0,1))
d=3
B=log(d)
def mean_spectrum(lam):
    return tuple(sum(lam[perm.index(i)] for perm in perms)/3 for i in range(3))
assert mean_spectrum(tuple(map(F,(1,0,0))))==(F(1,3),)*3
assert all(perms[0][i]!=perms[2][i] for i in range(3))
cnt=0
for n in (1,2,3):
    labels=list(product(range(3),repeat=n))
    cols=[tuple((sum(x*y for x,y in zip(s,a))+b)%3 for s in labels)
          for a in labels for b in range(3)]
    for i,j in combinations(range(len(labels)),2):
        c=Counter((col[i],col[j]) for col in cols)
        assert len(c)==9 and set(c.values())=={len(cols)//9}
        cnt+=1
print("Exact uniform pair counts and complement witnesses:",cnt)
lam=(F(1,2),F(1,4),F(1,4))
lap=lam[1],lam[0],lam[2]
avg,avp=map(mean_spectrum,(lam,lap))
assert sorted(lam)==sorted(lap) and avg==(F(1,3),)*3
assert avp==(F(5,12),F(1,3),F(1,4))
base=1-entropy(lam)/B
other=(entropy(avp)-entropy(lap))/B
assert 0<other<base
print("Limiting ratios from the two one-site averages: %.12f %.12f"%(base,other))

def crossing(atoms,c):
    H=sum(-count*p*log(p) for p,count in atoms)
    lo,hi=0,max(-log(p) for p,_ in atoms)
    for _ in range(90):
        C=(lo+hi)/2
        if sum(count*p*min(-log(p),C) for p,count in atoms)<c*H:
            lo=C
        else:
            hi=C
    return (lo+hi)/(2*H)
for delta in (.05,.1,.3):
    c=1-delta
    for n in (8,32,128,512):
        D=3**n
        assert abs(crossing([(1/D,D)],c)-c)<1e-12
        x=crossing([(delta,1),(c/(D-1),D-1)],c)
        H=entropy([delta,c])+c*log(D-1)
        exact=1+delta*log(delta)/(c*H)
        assert -log(delta)<exact*H<log((D-1)/c)
        assert abs(x-exact)<1e-12
    print("delta %.2f, l=512, scaled crossings flat %.5f and heavy %.8f"%(delta,c,x))

# Real qubit density matrix in Bloch coordinates (a,b) represents
# [(1+a,b),(b,1-a)] / 2. Reference is diagonal with first mass y.
# Test the two-sided deterministic bound with rank-one effects and
# noncommuting records. The relative-entropy bound uses the eigenvalues.
nchecked=0
for length in (1,.6,.2):
    rec=((length,0.),(-length,0.),(0.,length),(0.,-length))
    h=entropy([(1+length)/2,(1-length)/2])
    for p in ((.6,.25,.15),(.9,.06,.04),(.4,.35,.25)):
        for act in product(rec,repeat=3):
            a,b=[sum(pi*x for pi,x in zip(p,v)) for v in zip(*act)]
            r=hypot(a,b)
            J=entropy([(1+r)/2,(1-r)/2])-h
            miss=(1-length)/2
            false=sum(p[i]*p[j]*(1+(x*u+y*v)/length)/2
                      for i,(x,y) in enumerate(act) for j,(u,v) in enumerate(act) if i!=j)
            for y in (.5,.73):
                ds=[-h-(1+x)*log(y)/2-(1-x)*log(1-y)/2 for x,_ in act]
                for C in (0.,.25,.9,1.5,4.):
                    L=sum(pi*min(-log(pi),C) for pi in p)
                    dev=sum(pi*abs(di-C) for pi,di in zip(p,ds))
                    assert L-C*miss-log1p(exp(C)*false)-log(2)<=J+1e-12
                    assert J<=L+dev+log(2)+1e-12
                    nchecked+=1
print("Finite qubit inequality checks:",nchecked)

# Independent larger commuting example where (3) gives a positive lower bound.
D=1024
p=[.5]+[.5/(D-1)]*(D-1)
L=sum(x*min(-log(x),log(D)) for x in p)
assert 0 < L-log(2) <= entropy(p) <= L+log(2)

# Direct finite fragment entropy, with the same array and prior for each input.
# l=2 gives 27 sites. For m<=2 at least one of three complementary
# derangement witnesses survives for every pair, even for a coherent input.
def finite_records():
    words=list(product(range(3),repeat=2))
    cols=[tuple((sum(x*y for x,y in zip(s,a))+b)%3 for s in words)
          for a in words for b in range(3)]
    prior=(2,)+(1,)*8  # delta=1/5
    H=entropy(x/10 for x in prior)
    for m in (1,2):
        cnt=0
        sums=[0.]*3
        for Fm in combinations(cols,m):
            cnt+=1
            for idx,weights in enumerate(((4,0,0),(2,1,1),(1,2,1))):
                counts=[0]*(3**m)
                for s,v in enumerate(prior):
                    for source in product(range(3),repeat=m):
                        out=0
                        a=v
                        for col,i in zip(Fm,source):
                            a*=weights[i]
                            out=3*out+perms[col[s]][i]
                        counts[out]+=a
                assert sum(counts)==10*4**m
                h=entropy(x/4 for x in weights)
                J=entropy(x/(10*4**m) for x in counts)-m*h
                assert -1e-12<=J<=min(H,m*(B-h))+1e-12
                sums[idx]+=J
        assert cnt==(27 if m==1 else 351)
        assert sums[0]>sums[1]>sums[2]>0
        print("l=2, m=%d, %d subsets, exact counts, mean nats"% (m,cnt),
              *(("%.8f"%(x/cnt)) for x in sums))
finite_records()
print("All finite checks passed. They do not certify the asymptotic theorem.")
