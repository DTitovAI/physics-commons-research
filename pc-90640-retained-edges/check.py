"""Rational bounds for the insertion argument and a small circle-cut test."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
assert __debug__
def expbox(x):
    assert 0<=x<=1
    n=14
    s=sum(x**j/factorial(j) for j in range(n+1))
    return s,s+(x**(n+1)/factorial(n+1))/(1-x/Q(n+2))
def expup(x):return expbox(x)[1]
def explow(x):return expbox(x)[0]
def show(x):return str(x*10**6//1)+'/10^6 (floor)'
l,K=Q('.12'),Q('1.12')
eps=Q('.011')
assert expup(Q('.223'))<Q(5,4)
assert explow(Q('.71'))*(1-(1+eps)/2)>1
assert Q('.71')<1
def verify(a,b,tau,G,mu,M):
    print('beta interval',a,b)
    # beta^2/(exp(beta)-1) increases for beta in (0,1).
    assert a*a>=tau*(expup(a)-1)
    assert expup(b)-1<=G
    assert b*explow(b)/(explow(b)-1)<=mu
    assert tau*expup(b*l)/(1-l)<=M
    H=K*M*l*l/2
    assert K*M*l<1
    J=H/(1-K*M*l)
    B=1-10*G*H*mu
    assert B>0 and 1-20*G*H>0
    assert expup(20*J)<K*B
    D=expup(10*J+b*(expup(10*J)-1))
    F=(mu*D/B+2*G*K*tau*l)/(1-K*tau*l)
    assert 0<F*l<1
    area=(1-(1-F*l)**11)/(11*F)
    delta=tau*(1-20*G*H)*area/D
    print('B lower',show(B),'D upper rounded up',int(D*1000000)+1,'/10^6')
    print('F upper rounded up',int(F*1000000)+1,'/10^6','deletion lower',show(delta))
    assert delta>Q(11,1000)
    assert (1-Q(11,1000))*(1+eps)<1
for row in (('.223','.32','.198','.38','1.17','.24'),('.32','.71','.27','1.04','1.40','.335')):
    verify(*map(Q,row))

# Diagnostic on words, enumerating every possible pair of consecutive
# cyclic occurrences on a bond with no intervening incident bond.
# No length test is needed for this check of the word identity.
edges=((0,1),(1,2),(2,3),(3,0))
def application(w,x):
    for e in w:
        i,j=edges[e]
        x=j if x==i else i if x==j else x
    return x
def test(w):
    red=set()
    cut=set()
    for e in range(len(edges)):
        a=[j for j,t in enumerate(w) if t==e]
        if len(a)!=2:continue
        i,j=a
        for crossing,part in ((False,w[i+1:j]),(True,w[j+1:]+w[:i])):
            if all(set(edges[e]).isdisjoint(edges[t]) for t in part):
                red.add(e)
                if crossing:cut.add(e)
                break
    shorter=[e for e in w if e not in red]
    assert len(set(v for e in cut for v in edges[e]))==2*len(cut)
    for x in range(4):
        assert application(w,x)==application(cut,application(shorter,application(cut,x)))
    return bool(cut)
n=0
for w in product(range(4),repeat=7):
    n+=test(w)
print('length-seven words tested',4**7,'with a crossing pair',n)
assert n>0
print('finite checks passed')
