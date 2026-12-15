"""Exact certificate for the four mass lemma. Standard Python, assertions on."""
import itertools as it
from collections import Counter
from fractions import Fraction as R
from pathlib import Path
import json
if not __debug__:
    raise SystemExit("Enable assertions")

# Endpoints are scaled integers. Lower endpoints round down, upper ones up.
S=10**32
class I:
    __slots__="lo","hi"
    def __init__(self,x,y=None):
        if y is None:
            assert type(x) is int
            x=y=x*S
        assert type(x) is int and type(y) is int and x<=y
        self.lo,self.hi=x,y
    def __add__(a,b):
        if type(b) is int:b=I(b)
        return I(a.lo+b.lo,a.hi+b.hi)
    __radd__=__add__
    def __neg__(a):return I(-a.hi,-a.lo)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if type(b) is int:b=I(b)
        z=(a.lo*b.lo,a.hi*b.lo,a.lo*b.hi,a.hi*b.hi)
        return I(min(z)//S,-((-max(z))//S))
    __rmul__=__mul__
    def __truediv__(a,b):
        if type(b) is int:b=I(b)
        assert b.lo>0
        return a*I(S*S//b.hi,-((-S*S)//b.lo))
    def __rtruediv__(a,b):return I(b)/a

def pos(x):return x.lo>0
def sq(x):return x*x
def read(x):
    r=R(x)*S
    assert r.denominator==1
    return I(int(r),int(r))
coefs=[9,72,288,448,470,88,-208,-128,-15]
def polynomial(t):
    out=0
    for c in coefs:out=out*t+c
    return out
# Exactly one positive root by Descartes' sign rule.
lo,hi=0,S
while hi>lo+1:
    h=(lo+hi)//2
    if polynomial(R(h,S))<0:lo=h
    else:hi=h
assert polynomial(R(lo,S))<0<polynomial(R(hi,S))
q=I(lo,hi)
p=(1+q)/2
D=(1+2*p)/(3+p)
assert D.lo>69290770636*S//10**11 and D.hi<69290770638*S//10**11
print("D bracket",D.lo,D.hi,"over",S)
# The identities behind the one zero coefficient are proved in proof.md.
r2=1+q/sq(p)
r=(2*sq(q)*r2+(3*q-1)*(q+1))/(4*(1-sq(q)))
assert pos(r) and (sq(r)-r2).lo<=0<=(sq(r)-r2).hi
k=1-p
e=(1+4*p*k/r-2*sq(k))/(4*sq(p))
aw=2*(1-e)*p-(1-2*e)*k*r
ab=2*(1-e)*p-k*r
ba=2*e*(p-k/r)
w=e*(1+p)/p
critical=[e,w,aw,ba,ab,w,ab,ba,aw]
data=json.loads(Path(__file__).with_name("tree.json").read_text(),parse_float=str)
tests=[critical,critical]+[[read(x) for x in v] for v in data['tests']]
for t in tests:assert len(t)==9 and pos(1-t[0]) and all(map(pos,t))

# A product of linear forms in the four barycentric variables.
N=range(4)
one=[I(1)]*4
def mul(*rows):
    out={(0,0,0,0):I(1)}
    for row in rows:
        nex={}
        for key,z in out.items():
            for i in N:
                u=key[:i]+(key[i]+1,)+key[i+1:]
                nex[u]=nex.get(u,0)+z*row[i]
        out=nex
    return out
def sub(A,B,f=1):
    assert A.keys()==B.keys()
    return {u:t-f*B[u] for u,t in A.items()}
def H(M,j,degree):
    w,a,b,c=zip(*M)
    s=(a,b)[j-1]
    more=[one]*(degree-2)
    return sub(mul([2*x for x in w],c,*more),mul(s,[D-x for x in s],*more))
def polynomial_test(M,z):
    y,t=z[1:5],z[5:]
    G=[]
    for i in N:
        e=z[0] if i%2==0 else 1-z[0]
        cost=1+sq(y[i]+t[i])/(4*e)+sq(y[i]-t[i])/(4*(1-e))
        g=[(D-m[i])*(y[i]+t[i])-m[i]*cost for m in M]
        assert all(map(pos,g))
        G.append(g)
    F=mul(*G)
    for i in N:
        j=(i+1)%4
        x=[2*m[i]+m[j]-D for m in M]
        v=[m[i]+2*m[j]-D for m in M]
        F=sub(F,mul(x,v,G[(i+2)%4],G[(i+3)%4]),sq(t[i]+y[j])/4)
    return F
E=[p/(3+p)]+[1/(3+p)]*3
O=[I(1)/4]*4
U=[D-I(1)/2,1-D]*2
V=[D/3,1-D,D/3,D/3]
W=[D/3,D/3,1-D,D/3]
counts=Counter()
def verify(M,tree,depth=0):
    counts['nodes']+=1
    counts['depth']=max(counts['depth'],depth)
    if type(tree) is list:
        i,j,l,r=tree
        assert type(i) is type(j) is int and 0<=i<j<4
        mid=[(x+y)/2 for x,y in zip(M[i],M[j])]
        for a,part in [(j,l),(i,r)]:
            C=M.copy()
            C[a]=mid
            verify(C,part,depth+1)
        return
    assert type(tree) is int and -2<=tree<len(tests)
    if tree<0:
        assert all(t.hi<0 for t in H(M,-tree,4).values())
        counts['infeasible']+=1
        return
    e=tests[tree][0]
    # For the outlier test, the required inequalities are concave after
    # dividing by b or a. It suffices to check the simplex vertices.
    for w,a,b,c in M:
        margin=D-a-b
        assert pos(4*(1-e)*b*margin-a*a)
        assert pos(4*e*a*margin-b*b)
        counts['outlier bounds']+=2
    F=polynomial_test(M,tests[tree])
    if tree==1:F=sub(F,H(M,2,4),I(31)/2000)
    assert len(F)==35
    for u,t in F.items():
        if u==(4,0,0,0) and M[0] is E and tree in (0,1):
            assert t.lo<=0<=t.hi
            counts['analytic zeros']+=1
        else:
            assert pos(t),(u,t.lo)
            counts['positive coefficients']+=1
    counts['certified']+=1
L,Rt=data['trees']
verify([E,O,V,U],L)
verify([E,O,V,W],Rt)
print(dict(sorted(counts.items())))
print('Four-mass certificate passed.')

