"""Run with Python 3.9+ (standard library). No network or external data."""
from fractions import Fraction as Q
from math import log, exp, expm1, tanh, asinh, sqrt, prod, isclose
from random import Random

assert __debug__
rng = Random(227031)


def near(a, b, tol=3e-10):
    assert isclose(a,b,rel_tol=tol,abs_tol=tol), (a,b)


def engine(states, rates, pi):
    """Verify stationarity and evaluate partial MI from conditionals."""
    assert sum(pi.values()) == 1
    incoming = {i: Q(0) for i in states}
    mx, my = {}, {}
    for i, p in pi.items():
        x,y = i
        mx[x] = mx.get(x,Q(0))+p
        my[y] = my.get(y,Q(0))+p
    ix, iy = 0., 0.
    for (i,j),k in rates.items():
        assert (i[0]==j[0]) != (i[1]==j[1])
        f = pi[i]*k
        incoming[i] -= f
        incoming[j] += f
        if i[1]==j[1]:
            ix += float(f)*log(pi[j]*mx[i[0]]/(pi[i]*mx[j[0]]))
        else:
            iy += float(f)*log(pi[j]*my[i[1]]/(pi[i]*my[j[1]]))
    assert not any(incoming.values())
    near(ix,-iy)
    return ix


def branch(h, s, t, odds):
    # exp(d)=2*odds^2 and exp(w)=2, equal logits.
    n = 2*h+1
    p = odds/(1+odds)
    F,R,f,r = s*p,s*(1-p),t*p,t*(1-p)
    assert F*f == odds**2*R*r
    energy_ratio = 2*odds**2*h*r/F
    k,pi = {}, {}
    cur = Q(0)
    for i in range(n):
        a=(i,i)
        pi[a]=t/(n*(s+t))
        for u in range(1,h+1):
            j=(i+u)%n
            b=(j,i)
            c=(j,j)
            k[a,b]=F/h
            k[b,a]=r
            k[b,c]=f
            k[c,b]=R/h
            assert 2*k[b,c] == energy_ratio*k[c,b]
            assert k[a,b]*energy_ratio == 2*odds**2*k[b,a]
            pi[b]=s/(n*h*(s+t))
            cur += pi[b]*f - t/(n*(s+t))*R/h
    assert cur == s*t/(s+t)*(2*p-1)
    near(engine(pi,k,pi), float(cur)*log(s/(h*t)))
    return cur


for h in (1,2,3,4,9,16,31):
    for odds in (Q(5,4),Q(2),Q(5)):
        optimum = branch(h,Q(1),Q(1),odds)
        zero = branch(h,Q(1),Q(1,h),odds)
        assert optimum/zero == Q(h+1,2)
    print("shared paths",h,"power ratio",optimum/zero)
assert branch(4,Q(1),Q(1),Q(2))/branch(4,Q(1),Q(1,4),Q(2))>2


def split(c,A):
    weights=[a+b for a,b in zip(c,c[1:]+c[:1])]
    def forces(mu):
        return [2*asinh(sqrt(w/(4*mu))) for w in weights]
    lo,hi=0.,1.
    while sum(forces(hi))>A:
        hi*=2
    for _ in range(110):
        mid=(lo+hi)/2
        if sum(forces(mid))>A:
            lo=mid
        else:
            hi=mid
    a=forces(hi)
    near(sum(a),A)
    return a


def masses(c,a):
    b=[1/expm1(x) for x in a]
    return [d*(1+b[i-1]+b[i]) for i,d in enumerate(c)]


def penalty(u,g):
    b=sum(w*log(v) for w,v in zip(g,u))
    if abs(b)<1e-13:
        return u[:]
    def trial(t):
        return [max(v,t*abs(w)) if w*b<0 else v for w,v in zip(g,u)]
    def excess(t):
        return sum(w*log(v) for w,v in zip(g,trial(t)))*b
    lo,hi=0.,1.
    while excess(hi)>0:
        hi*=2
    for _ in range(100):
        mid=(lo+hi)/2
        if excess(mid)>0:
            lo=mid
        else:
            hi=mid
    v=trial(hi)
    near(sum(w*log(z) for w,z in zip(g,v)),0)
    return v


pen=penalty([1.,7.,2.,4.],[-1,1,-2,2])
# v0 * v2^2 = 112, v2 = 2*v0.
near(pen[0]**3,28)
near(pen[2],2*pen[0])
for test in range(3000):
    m=rng.randrange(2,9)
    A=rng.uniform(.2,12)
    c=[exp(rng.uniform(-3,3)) for _ in range(2*m)]
    raw=[rng.uniform(.03,4) for _ in c]
    a=[A*x/sum(raw) for x in raw]
    opt=masses(c,split(c,A))
    assert sum(opt)<=sum(masses(c,a))+1e-10
    g=[-1,1]*m
    v=penalty(opt,g)
    assert sum(opt)<=sum(v)<2*sum(opt)
    cm,cp=c[:2]
    u=masses([cm,cp]*m,a)
    z=exp(rng.uniform(-3,3))
    k=1/tanh(A/(4*m))
    lower=m*k*(1+z)*max(cm,cp/z)
    e=sum(g[i]*log(u[i]) for i in range(2*m))/m
    fac=z/exp(e)
    adjusted=[u[i]*max(1.,fac if i%2 else 1/fac) for i in range(2*m)]
    near(sum(w*log(x) for w,x in zip(g,adjusted)),m*log(z))
    assert sum(adjusted)+1e-9>=lower
    o=masses([cm,cp]*m,split([cm,cp]*m,A))
    near(sum(penalty(o,g)),2*m*k*max(cm,cp))
    near(sum(o),m*k*(cm+cp))
print("cycle force / clock / full information frontier tests",test+1)


def balanced(L,n):
    # Exact solution of the row multiplier equations, last coordinate fixed.
    a=[[Q(0)]*(n+1) for _ in range(n)]
    for (i,j),v in L.items():
        a[i][i]-=v
        a[j][i]+=v
    a[-1]=[Q(0)]*(n-1)+[Q(1),Q(1)]
    for i in range(n):
        pivot=next(k for k in range(i,n) if a[k][i])
        a[i],a[pivot]=a[pivot],a[i]
        a[i]=[x/a[i][i] for x in a[i]]
        for k in range(n):
            if k!=i:
                a[k]=[x-a[k][i]*y for x,y in zip(a[k],a[i])]
    m=[z[n] for z in a]
    m=[v/max(m) for v in m]
    assert min(m)>0
    F={(i,j):v*m[i] for (i,j),v in L.items()}
    r=[sum(v for (i,j),v in F.items() if i==a) for a in range(n)]
    for k in range(n):
        assert r[k]==sum(v for (i,j),v in F.items() if j==k)
    return m,F,r


def bridges(ep,chord,same_turn=False):
    # Two oppositely biased squares, a tree bond, optionally a weak chord.
    L={}
    for b in (0,4):
        for a in range(4):
            i,j=b+a,b+(a+1)%4
            L[i,j]=Q(2)
            L[j,i]=Q(1)
    j=4 if same_turn else 5
    L[0,j]=L[j,0]=ep
    if chord:
        L[3,7],L[7,3]=4*ep**2,ep**2/4
    m,F,r=balanced(L,8)
    for i,j in L:
        assert F[i,j]*m[j]*L[j,i]==F[j,i]*m[i]*L[i,j]
    c=[1,3,1,3,3,1,3,1]
    u=[c[i]*r[i] for i in range(8)]
    xy=[(0,0),(1,0),(1,1),(0,1),(2,0),(3,0),(3,1),(2,1)]
    g=[Q(0)]*8
    for (i,j),v in F.items():
        if xy[i][1]==xy[j][1]:
            g[i]-=v
            g[j]+=v
    rates={(xy[i],xy[j]):v/u[i] for (i,j),v in F.items()}
    probs={xy[i]:u[i]/sum(u) for i in range(8)}
    info=engine(probs,rates,probs)
    near(info,sum(w*log(a) for w,a in zip(g,u))/sum(u))
    v=penalty(u,g)
    if same_turn:
        assert info<0 and sum(v)>sum(u)
    elif not chord:
        assert prod(x for x,d in zip(u,g) if d>0)==prod(x for x,d in zip(u,g) if d<0)
        assert v==u
    return 1.-float(min(m)), float(sum(v)), info


bridges(Q(1,100),False,True)
print('same-turn bridge requires a residence correction')
for chord in (False,True):
    errs=[]
    for power in [2,4,6,8]:
        a,b,c=bridges(Q(1,10**power),chord)
        errs.append(max(a,abs(b-48),abs(c)))
    assert all(x>y for x,y in zip(errs,errs[1:])) and errs[-1]<2e-5
    print("tie + bridge, extra chord",chord,"last max discrepancy < 2e-5")
# Compact benchmark in section 9.
assert branch(2,Q(1),Q(1),Q(3))==Q(1,4)
assert branch(2,Q(1),Q(1,2),Q(3))==Q(1,6)
E=15*Q(29,30)**80/80
assert E*2<Q(1,20)
def logpoly(x):
    return -sum((1-x)**j/j for j in range(1,80))
for a in range(5,11):
    for b in range(5,11):
        s,t=Q(a,10),Q(b,10)
        j=s*t/(2*(s+t))
        x,y=s/(10*(s+t)),t/(5*(s+t))
        dm=j*(logpoly(x)-logpoly(y))
        assert min(x,y)>=Q(1,30)
        if j>=Q(1,5):
            assert 4*s<=6*t and dm < -E
        if s==2*t:
            assert dm==0
print('degree 79 filter, exact sample grid 36, twice the uniform error below 1/20')
print("OK")
