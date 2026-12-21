"""Exact rational two-level stress test in a real basis. No simulation."""
from fractions import Fraction as F
from math import sqrt,log
def add(*args):
    return tuple(map(sum,zip(*args)))
def sc(k,x):
    return tuple(k*v for v in x)
def sub(x,y):
    return add(x,sc(-1,y))
def tr(x):
    return x[0]+x[3]
def tp(x):
    return x[0],x[2],x[1],x[3]
def mul(x,y,*rest):
    a,b,c,d=x
    e,f,g,h=y
    z=a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h
    return mul(z,*rest) if rest else z
def sq(x):
    return mul(x,x)
def det(x):
    return x[0]*x[3]-x[1]*x[2]
def inv(x):
    return sc(F(1,det(x)),(x[3],-x[1],-x[2],x[0]))
def width(x):
    return sqrt((x[0]-x[3])**2+4*x[1]**2)
def solve(op,b):
    # real symmetric unknown, three independent entries
    coeff=list(zip(*(op(x) for x in [(1,0,0,0),(0,1,1,0),(0,0,0,1)])))
    a=[list(map(F,(*r,s))) for r,s in zip(coeff,b)]
    assert len(a)==3
    for i in range(3):
        k=next(t for t in range(i,3) if a[t][i])
        a[k],a[i]=a[i],a[k]
        pivot=a[i][i]
        a[i]=[v/pivot for v in a[i]]
        for k in range(3):
            if k!=i:a[k]=list(sub(a[k],sc(a[k][i],a[i])))
    p,q,r=[row[-1] for row in a]
    return p,q,q,r
I=(1,0,0,1)
O=(0,0,0,0)
L=(0,1,0,0)
jumps=[(7,1,L),(1,-1,tp(L))]
G=(-F(1,2),-1,1,-F(7,2))
A=(1,0,0,7)
W=(-1,0,0,7)
def live(x):
    return add(mul(G,x),mul(x,tp(G)))
def forward(x):
    return add(live(x),*(sc(k,mul(l,x,tp(l))) for k,_,l in jumps))
def backward(x):
    return add(mul(tp(G),x),mul(x,G),*(sc(k,mul(tp(l),x,l)) for k,_,l in jumps))
pi=solve(lambda x:(*forward(x)[:2],tr(x)),[0,0,1])
assert forward(pi)==O and tr(pi)==1 and det(pi)>0
def avg(x):
    return tr(mul(pi,x))
def P(x):
    target=sub(x,sc(avg(x),I))
    v=solve(lambda z:(*backward(z)[:2],avg(z)),[*target[:2],0])
    assert backward(v)==target and not avg(v)
    return v
j=avg(W)
U=P(W)
V=sub(U,sc(U[0],I))
B=[add(sc(w,l),mul(l,U),sc(-1,mul(U,l))) for k,w,l in jumps]
Y=add(*(sc(k,mul(tp(b),b)) for (k,w,l),b in zip(jumps,B)))
D=avg(Y)
Z=P(Y)
R=solve(lambda x:(*live(x)[:2],live(x)[3]),[-pi[0],-pi[1],-pi[3]])
assert live(R)==sc(-1,pi) and R[0]>0 and det(R)>0
m=tr(mul(A,inv(R)))
alpha=4*j*j/m
def pair(Blist):
    return sum(k*tr(mul(R,tp(mul(l,inv(R))),b)) for (k,w,l),b in zip(jumps,Blist))
assert pair(B)==2*j
assert pair([mul(l,inv(R)) for k,w,l in jumps])==m
a=[k*avg(mul(tp(l),l)) for k,w,l in jumps]
r=sum(k*w*avg(mul(tp(l),b)) for (k,w,l),b in zip(jumps,B))*j/sum(a)
assert j==F(1,3) and r==0
print('pi',*pi,'U',*U,'R',*R)
print('j',j,'r',r,'D',D,'m',m,'alpha',alpha,'floor Var',alpha/j**2)
def N(x):
    return add(sc(x,I),V)
def M(x):
    return sc(1/j,N(x)) if x>0 else O
def S(x):
    return add(sq(N(x)),sc(D/j,N(x)),sc(-1,Z))
def M2(x):
    return sc(1/j**2,sub(S(x),sc(S(0)[0],I))) if x>0 else O
def act(f,x):
    return add(mul(tp(G),f(x)),mul(f(x),G),*(sc(k,mul(tp(l),f(x-w),l)) for k,w,l in jumps))
def grad(f,x):
    return [sub(mul(f(x-w),l),mul(l,f(x))) for k,w,l in jumps]
for x in (1,2,3,8,50,1000):
    assert act(M,x)==sc(-1,I)
    assert act(M2,x)==sc(-2,M(x))
    gm=grad(M,x)
    assert -j*pair(gm)==2*j
    assert pair(grad(lambda u:sub(N(u),sc(j,M(u))),x))==0
    q=add(*(sc(k,mul(tp(g),g)) for (k,w,l),g in zip(jumps,gm)))
    assert q==add(act(lambda n:sq(M(n)),x),sc(2,M(x)))
    mean=avg(M(x))
    var=avg(M2(x))-mean**2
    v=D*mean+Z[0]
    assert v>=alpha
    assert float(j*j*var)+1e-9>=float(alpha)+max(0,sqrt(v-alpha)-width(U)/2)**2
    print('level',x,'mean',mean,'variance',var,'CV2',round(float(var/mean**2),9))
print('Exact checks on signed recurrences, boundary and orthogonality passed.')
# Matrix-entry projection in a stationary eigenbasis. Floating cross-check.
u=sqrt(5)/3
p=(1+u)/2
e=((pi[0]-1+p)/u,pi[1]/u,pi[2]/u,(pi[3]-1+p)/u)
Pj=(e,sub(I,e))
lam=(p,1-p)
F0=r0=rabs=proj=sigma=0.
for i in (0,1):
    for h in (0,1):
        ell=mul(Pj[i],L,Pj[h])
        g=tr(mul(tp(ell),ell))
        f,b=7*lam[h]*g,lam[i]*g
        z=(7*lam[h]+lam[i])*tr(mul(tp(ell),B[0]))
        F0+=(f-b)**2/(f+b)
        sigma+=(f-b)*log(f/b)
        r0+=(f-b)*z/(f+b)
        rabs+=abs((f-b)*z/(f+b))
        proj+=z*z/(f+b)
        print('entry',i,h,'signed response',round((f-b)*z/(f+b),9))
assert abs(sigma-float(j)*log(7))<1e-12
assert 2*F0<=sigma and rabs>0 and proj<=D+1e-12
print('resolved rate',round(F0,8),'signed',round(r0,8),'absolute',round(rabs,8),'projected power',round(proj,8))
print('entropy rate lower bound on D',round(2*rabs*rabs/sigma+float(D)-proj,8))
# Endpoint-free form of (1), using only mean stopped reference entropy
# as stopping input. K is minus log(pi), computed by its two projections.
K=add(*(sc(-log(t),s) for t,s in zip(lam,Pj)))
ref=add(sc(log(7),U),K)
assert abs(float(rabs)-0.26646027)<1e-8
assert abs(float(proj)-float(D))<1e-12
assert alpha/j**2==F(73,5904)
for n in (1,2,8,100,10000):
    mean=3*n-F(2,3)
    var=10*n-F(17,18)
    assert mean==avg(M(n)) and var==avg(M2(n))-mean**2
    Sigma=n*log(7)+K[0]-avg(K)
    assert abs(sigma*float(mean)-(Sigma-ref[0]+avg(ref)))<1e-10
    lower=max(n/7,(n-width(U))/float(j))
    upper=(n+width(U))/float(j)
    assert lower<=mean<=upper
    v=2*rabs**2*lower**2/(Sigma+width(ref))-width(Z)  # omit Q
    rhs=(float(alpha)+max(0,sqrt(max(0,v-float(alpha)))-width(U)/2)**2)/(float(j)*upper)**2
    assert 0<rhs<=float(var/mean**2)
    hazard=1/(7*upper)**2
    if n==8:
        assert rhs>hazard and rhs>max(0,sqrt(max(0,v))-width(U)/2)**2/(float(j)*upper)**2
    if n==1:assert rhs<hazard
    print('hazard lower bound',format(hazard,'.10g'))
    print('entropy bound on CV2 at',n,format(rhs,'.10g'),'actual',format(float(var/mean**2),'.10g'))

# Independent check on scalar walks including incommensurate steps.
for steps in [[(1.,3.,2.)],[(1.,3.,1.),(sqrt(2),2.,1.)]]:
    drift=sum(w*(f-g) for w,f,g in steps)
    rate=sum((f-g)*log(f/g) for w,f,g in steps)
    dval=sum(w*w*(f+g) for w,f,g in steps)
    assert dval>=2*drift**2/rate
    floor=(drift/sum(f+g for _,f,g in steps))**2
    b=0 if len(steps)==1 else max(w for w,_,_ in steps)
    for n in (1,11,10**6):
        low=n/drift
        high=(n+b)/drift
        # use the entropy-rate upper bound rate*high, Z=0 here
        v=2*drift**2*low**2/(rate*high)
        cost=floor+max(0,sqrt(max(0,v-floor))-b/2)**2
        assert 0<cost<=dval*high
        if n==10**6:
            assert abs(rate*low*cost/(drift**2*high**2)-2)<0.01
print('Scalar entropy limit and overshoot input checks passed.')
