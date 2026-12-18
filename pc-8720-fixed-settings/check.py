"""Independent finite checks for the fixed-settings threshold. Standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb

def decompose(m, n, a, b, c):
    # Weights of full x singleton, singleton x full, A only, B only, empty.
    D = m*n-1
    assert D*c <= (m-1)*a + (n-1)*b
    u = min(c, (a-c)/(n-1))
    v = c-u
    weights = n*u, m*v, a-c-(n-1)*u, b-c-(m-1)*v, 1-a-b+c
    U, V, X, Y, Z = weights
    assert min(weights) >= 0 and sum(weights)==1
    assert U+V/m+X==a and U/n+V+Y==b and U/n+V/m==c
    return weights

def masks():
    sizes = grid = 0
    for m,n in product(range(2,10),repeat=2):
        D = m*n-1
        e = F(m+n-2,D)
        decompose(m,n,e,e,e*e)
        for r,s in product(range(m+1),range(n+1)):
            bad = (r*s+3)//4 if min(r,s)>=2 else 0
            assert D*(r*s-4*bad) <= n*(m-1)*r+m*(n-1)*s
            if min(r,s)>=2:
                assert 4*comb(r,2)*comb(s,2)==r*s*(r-1)*(s-1)
            sizes+=1
        for i,j in product(range(13),repeat=2):
            a,b=F(i,12),F(j,12)
            for k in range(max(0,i+j-12),min(i,j)+1):
                c=F(k,12)
                if D*c<=(m-1)*a+(n-1)*b:
                    decompose(m,n,a,b,c)
                    grid+=1
    print("mask size checks",sizes,"exact profile decompositions",grid)

def sign_test():
    # All deterministic answers and erasures with an active 2x2 CHSH block.
    words=0
    for L in range(1,5):
        al=[None]+list(product((0,1),repeat=L))
        for a0,a1,b0,b1 in product(al,repeat=4):
            A=(a0,a1)
            B=(b0,b1)
            r=sum(w is not None for w in A)
            s=sum(w is not None for w in B)
            wins=[sum((p^q)==x*y for p,q in zip(a,b))
                    for x,a in enumerate(A) for y,b in enumerate(B)
                    if a is not None and b is not None]
            if r*s==4:
                assert sum(wins)<=3*L
            bad=sum(4*z<=3*L for z in wins)
            assert 3*(r*s-4*bad)<=2*(r+s)
            words+=1
    print("full deterministic word tables incl erasures",words)
    # Thresholded Hamming score on the four incident edges of a rectangle.
    assert F(7,5)**2 < 2 # (2+sqrt(2))/4 > 17/20
    print("at exactly 3/4 four local cells can tie (all four losing positions)")
    losses=set()
    for a0,a1,b0,b1 in product((0,1),repeat=4):
        L=[2*x+y for x,a in enumerate([a0,a1]) for y,b in enumerate([b0,b1]) if (a^b)!=x*y]
        if len(L)==1: losses.add(L[0])
    assert losses==set(range(4))

def exact_failure(t):
    # CHSH win chance w>17/20. Coupling independent coins bounds lower tail.
    return F(sum(comb(t,i)*17**i*3**(t-i) for i in range(3*t//4+1)),20**t)

def certificates():
    t=512
    f=exact_failure(t)
    print("per active bit-pair failure below",str(F(1,10**8)) if f<F(1,10**8) else float(f))
    for m,n in [(2,2),(2,5),(3,3),(4,7),(8,8),(10,13)]:
        D=m*n-1
        e=F(m+n-2,D)
        eta=e+F(1,1000)
        slack=eta*(eta-e)
        k=(m-1).bit_length()
        h=(n-1).bit_length()
        for x,y in combinations(range(m),2):
            for i,j in combinations(range(n),2):
                assert any(((x^y)>>a)&1 and ((i^j)>>b)&1
                           for a,b in product(range(k),range(h)))
        lower=slack-4*eta**2*k*h*f
        assert lower>0
        print("settings",m,n,"critical",e,"eta",eta,"word bits",t*k*h,
              "normalized violation larger than",F(int(lower*10**10)-1,10**10))

def sparse():
    # Check a frustrated sign around a cycle.
    # The expression below is a sufficient exact test using cos(x)>=1-x^2/2.
    for k in range(4,66,2):
        assert F(22,7)**2 < 4*k
        parities=[]
        if k<=14:
            for assignment in product((0,1),repeat=k):
                bad=sum((assignment[i]^assignment[(i+1)%k])!=(i==k-1) for i in range(k))
                parities.append(bad)
            assert min(parities)==1
    print("even-cycle parity exhaustively through 14, analytic gap check through 64")

def cycle_model():
    # Independent construction. Delete one vertex uniformly, or erase everything.
    for v in range(4,34,2):
        eta=F(v-2,v-1)
        active=eta*v/(v-1)
        assert 0<active<1
        for i in range(v):
            assert sum(active/v for j in range(v) if j!=i)==eta
            assert sum(active/v for j in range(v) if j not in (i,(i+1)%v))==eta**2
    count=0
    for v in range(4,17,2):
        for live in product((0,1),repeat=v):
            V=sum(live)
            E=sum(live[i]*live[(i+1)%v] for i in range(v))
            if V<v:
                assert E*(v-1)<=V*(v-2)
            else:
                assert E*(v-1)>V*(v-2)
            count+=1
    print("cycle profile replay through 32 vertices, enumerated masks",count)

def all_three_by_three_graphs():
    # Hold a graph fixed and independently detect cycles by two tests,
    # edge insertion into components and direct listing of all 4/6-cycles.
    vertices=range(6)
    edges=list(product(range(3),range(3,6)))
    def subset(E,i):return [e for b,e in enumerate(E) if (i>>b)&1]
    def acyclic(E):
        labels=list(vertices)
        for i,j in E:
            a,b=labels[i],labels[j]
            if a==b:return False
            labels=[a if x==b else x for x in labels]
        return True
    cycles=[]
    for s in [4,6]:
        for f in combinations(edges,s):
            if all(sum(i in e for e in f) in [0,2] for i in vertices):
                cycles.append(frozenset(f))
    assert len(cycles)==15
    count=cyclic=0
    for g in range(512):
        graph=subset(edges,g)
        for w in range(64):
            live=set(subset(vertices,w))
            F=[e for e in graph if set(e)<=live]
            hascycle=any(C.issubset(F) for C in cycles)
            assert hascycle != acyclic(F)
            count+=1
            cyclic+=int(hascycle)
    print("graphs x masks",count,"with live cycle",cyclic)

if __name__=='__main__':
    masks()
    sign_test()
    certificates()
    sparse()
    cycle_model()
    all_three_by_three_graphs()
