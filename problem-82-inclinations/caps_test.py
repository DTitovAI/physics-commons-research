"""Diagnostic on a pair of menus with two settings per group. Exact rational arithmetic."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
if not __debug__: raise RuntimeError("enable assertions")
data=json.loads(Path(__file__).with_name("reserve5000.json").read_text())
V=[tuple(F(t,5) for t in v) for v in
    [(0,0,5),(5,0,0),(0,5,0),(3,0,4),(0,3,4),(-3,0,4),(0,-3,4),(4,0,3)]]
c=F(3,5)
s=F(4,5)
T=(s,s,F(1))
tau=F(1,5000)
eps=2*tau
sign=(-1,1)
d=4*eps
ell=(1+c)*eps/9
M=(1+c)/18
def norm2(a,b): return sum((x-y)**2 for x,y in zip(a,b))
def turn(a,h,w):
    u=(h+1)%3; v=(h+2)%3
    C=(1-w*w)/(1+w*w); S=2*w/(1+w*w)
    b=list(a)
    b[u],b[v]=C*a[u]-S*a[v],S*a[u]+C*a[v]
    assert sum(t*t for t in b)==1 and 0<norm2(a,b)<=eps**2
    return tuple(b)
A=[(m,t) for m,a in enumerate(V) for t in (a,turn(a,(a.index(max(a,key=abs))+1)%3,tau))]
B=[(m,t) for m,b in enumerate(V) for t in (b,turn(b,(b.index(max(b,key=abs))+2)%3,-tau))]
def born(a,b,i,j):
    # Observed qubit effects, the y axis on side B was reflected.
    return (4*(1+i*a[2])*(1+j*b[2])+(1-i*a[2])*(1-j*b[2])
            +4*i*j*(a[0]*b[0]+a[1]*b[1]))/45
def R(a,i):
    return tuple(((c if h==2 else 0)+i*T[h]*a[h])/(1+i*c*a[2]) for h in range(3))
def correction(a,b,m,n,i,j):
    x,y=V[m],V[n]
    total=left=right=joint=F(0)
    def add(w,P,Q):
        nonlocal total,left,right,joint
        assert w>=0 and 0<=P<=1 and 0<=Q<=1
        total+=w
        left+=w*P
        right+=w*Q
        joint+=w*P*Q
    if born(x,y,i,j)>0:
        U=born(a,y,i,j)-born(x,y,i,j)
        W=born(x,b,i,j)-born(x,y,i,j)
        add(tau-2*ell-sum(T)*eps**2/9,1,1)
        add(2*ell,(ell+U)/(2*ell),1)
        add(2*ell,1,(ell+W)/(2*ell))
        for h,r in product(range(3),sign):
            add(2*T[h]*eps**2/9,(1+r*(a[h]-x[h])/eps)/2,
                (1+r*i*j*(b[h]-y[h])/eps)/2)
    else:
        thin=(1+i*c*a[2])/(1+c)
        assert 0<=thin<=1
        for h in range(3):
            X=R(a,i)[h]-R(x,i)[h]
            Y=-j*(b[h]-y[h])
            assert max(abs(X),abs(Y))<=d
            for r in sign:
                # Exact areas for both orders of the shared thresholds.
                total+=4*d*d*M
                left+=M*thin*(d-r*X)**2
                right+=M*(d+r*Y)**2
                joint+=M*thin*max(F(0),r*(Y-X))**2
    return total,left,right,joint
Q={}
for w,f,g in data['entries']:
    for l,r in ((f,g),(g,f)):
        for m,i in enumerate(l):
            for n,j in enumerate(r):
                key=m,n,i,j
                Q[key]=Q.get(key,0)+w
Q={k:F(x,data['denominator']) for k,x in Q.items()}
L={}; H={}; masses={}; double={}
for (m,a),(n,b),i,j in product(A,B,sign,sign):
    mass,P,U,J=correction(a,b,m,n,i,j)
    for obj,key,v in ((masses,(m,n,i,j),mass),(L,(a,i,n,j),P),(H,(b,j,m,i),U)):
        assert v==obj.setdefault(key,v)
    double[a,b,i,j]=J
silent=1-F(562,625)-sum(masses.values())-4*F(134,10)*tau
assert silent>=0
single={}
for side,menu,charges in ((0,A,L),(1,B,H)):
    for (m,a),i in product(menu,sign):
        # Marginal of the discrete residual; make the opposite input arbitrary.
        base=sum(Q.get((m,n,i,j) if not side else (n,m,j,i),0) for n in [0] for j in [-1,0,1])
        fill=(1+i*c*a[2])/3-base-sum(charges[a,i,n,j] for n,j in product(range(8),sign))
        assert F(108,100)*tau<=fill<=F(134,10)*tau
        single[side,a,i]=fill
tested=0
for (m,a),(n,b) in product(A,B):
    actual={}
    for i,j in product(sign,sign):
        actual[i,j]=Q.get((m,n,i,j),0)+double[a,b,i,j]
    for i in sign:
        actual[i,0]=Q.get((m,n,i,0),0)+single[0,a,i]+sum(L[a,i,k,j] for k,j in product(range(8),sign))-sum(double[a,b,i,j] for j in sign)
        actual[0,i]=Q.get((m,n,0,i),0)+single[1,b,i]+sum(H[b,i,k,j] for k,j in product(range(8),sign))-sum(double[a,b,j,i] for j in sign)
    actual[0,0]=1-sum(actual.values())
    for (i,j),value in actual.items():
        assert value==born(a,b,i,j)>=0
        tested+=1
print('Exact diagnostics, two choices per group on each arm:',tested,'cells; all nine entries agree')
print('Unused mass:',silent,'; four one-sign blocks in range')
