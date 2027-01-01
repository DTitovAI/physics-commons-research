"""Finite tests for the adjacent-pair and reflection arguments (standard library only)."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb

def ordered(n,h):
    # Three independent Bernoulli walks at p=1/2. Integer path counts.
    start = (0,h,2*h)
    table={start:1}
    for i in range(n):
        out=defaultdict(int)
        for state,count in table.items():
            for jump in product((0,1),repeat=3):
                a,b,c=tuple(x+y for x,y in zip(state,jump))
                if a<b<c:
                    out[a,b,c]+=count
        table=out
    def w(i,j):
        return comb(n,j-i) if i<=j<=i+n else 0
    detsum = 0
    for a in range(n+1):
        for b in range(max(h,a+1),h+n+1):
            for c in range(max(2*h,b+1),2*h+n+1):
                i,j,k=[w(0,d) for d in (a,b,c)]
                r,s,t=[w(h,d) for d in (a,b,c)]
                u,v,z=[w(2*h,d) for d in (a,b,c)]
                det = i*(s*z-t*v)-j*(r*z-t*u)+k*(r*v-s*u)
                assert det==table.get((a,b,c),0)
                detsum+=det
    assert detsum==sum(table.values())

def depletion(q,x):
    # Opportunity survival at a marked height. Truncate only a geometric tail.
    w=F(1)
    a,b=F(0),F(0)
    for j in range(1,61):
        a+=w
        b+=w*q**(j-1)
        w=w*q/(1-q**j)
    assert b-(1-q)*a==w*(1-q**60)
    assert abs(float(b/a-(1-q)))<1.e-9
    c=x*(1-x)
    # Expected number of consecutive failure/success pairs at the exact critical
    # mark law. At level d the last failure precedes the successful slot.
    total=F(0)
    for d in range(1,61):
        total+=c*(1-q)*q**d
    assert total==c*q*(1-q**60)
    # Reversing the adjacent pair would change this coefficient.
    assert c*q!=c

def mark_probability(p,s,q,m,h):
    # Run a killed chain and a separate path enumeration for the same slot event.
    alpha,beta=p*(1-s),s*(1-p)
    state={h:F(1)}
    for _ in range(m):
        nxt=defaultdict(F)
        for k,v in state.items():
            nxt[k+1]+=v*alpha
            if k:
                nxt[k-1]+=v*beta*(1-q**k)
            nxt[k]+=v*(1-alpha-beta)
        state=nxt
    by_paths=F(0)
    lower=F(0)
    for steps in product((-1,0,1),repeat=m):
        prob,surv,k=F(1),F(1),h
        for step in steps:
            prob*= {-1:beta,1:alpha,0:1-alpha-beta}[step]
            if step==-1:
                surv*=1-q**max(0,k)
            k+=step
        by_paths+=prob*(1-surv)
        if min(h+sum(steps[:i]) for i in range(1,m+1))<0:
            lower+=prob
    assert lower<=by_paths==1-sum(state.values())

def service(q):
    # Integrate over the shared uniform by cutting at both failure thresholds.
    n=0
    for z,h,a,b in product(range(7),range(7),[0,1],[0,1]):
        if a+b>1:continue
        # a: priority arrival, b: intermediate arrival. Service offered.
        top=F(0) if a else q**z
        all_fail=F(0) if a+b else q**(z+h)
        assert all_fail<=top
        for v,u,weight in [(0,0,1-top),(1,0,top-all_fail),(1,1,all_fail)]:
            if weight==0:continue
            new_z=z+a-1+v
            new_y=z+h+a+b-1+u
            assert new_y>=new_z>=0
            assert new_y-new_z==h+b+u-v
            if not (a or b):assert all_fail/top==q**h
            n+=1
    return n

if __name__=='__main__':
    count=0
    for n,h in product(range(1,12),range(1,5)):
        ordered(n,h)
        count+=1
    print('Ordered triples versus determinants:',count)
    checks=transitions=0
    for q in (F(1,4), F(1,2),F(2,3)):
        transitions+=service(q)
        for x in (F(1,3),F(1,2),F(3,4)):
            depletion(q,x)
        for p,s in ((F(1,3),F(1,2)),(F(2,5),F(2,5))):
            for h in range(6):
                mark_probability(p,s,q,4,h)
                checks+=1
    print('Priority transitions:',transitions)
    print('Killed chains versus free paths:',checks)
    print('Palm and stock identities: 9 parameter pairs')
    print('Finite checks passed. Convergence and removal of bins use the proof.')
