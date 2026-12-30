"""Rational enclosures. Every stored endpoint is an integer multiple of 10^-56."""
import json
from pathlib import Path
from math import comb
S = 10**56
class I:
    __slots__ = ('a','b')
    def __init__(self,a,b=None):
        if b is None:
            assert type(a)==int
            self.a=self.b=a*S
        else:
            assert a<=b
            self.a=a
            self.b=b
    def __neg__(x):
        return I(-x.b,-x.a)
    def __add__(x,y):
        if type(y)==int: y=I(y)
        return I(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __sub__(x,y):
        return x+(-y)
    def __rsub__(x,y):
        return (-x)+y
    def __mul__(x,y):
        if type(y)==int: y=I(y)
        s=x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b
        return I(min(s)//S,-((-max(s))//S))
    __rmul__=__mul__
    def __truediv__(x,y):
        if type(y)==int: y=I(y)
        assert y.a>0
        return x*I((S*S)//y.b,-((-S*S)//y.a))
    def line(x,p):
        return x.a*10**p//S,-((-x.b*10**p)//S)
def box(label,x,p):
    print(label,x.line(p),"units of 1e-"+str(p))
def check_binomial():
    # Distribution and first two moments used in the polynomial step.
    for m in (3,8,17,32):
        for a in range(8):
            v=[comb(m,j)*a**j*(7-a)**(m-j) for j in range(m+1)]
            assert sum(v)==7**m
            assert sum(j*w for j,w in enumerate(v))==m*a*7**(m-1)
            assert sum((7*j-m*a)**2*w for j,w in enumerate(v))==m*a*(7-a)*7**m
    print("32 binomial mass, mean and variance checks passed")
assert __debug__, "Use Python without -O"
check_binomial()
def tab(op): return [[op(i,j) for j in range(3)] for i in range(3)]
def eye(c): return tab(lambda i,j:c if i==j else I(0))
def shift(M,x,T):return tab(lambda i,j:M[i][j]+x*T[i][j])
def prod(M,T):return tab(lambda i,j:sum(M[i][q]*T[q][j] for q in range(3)))
def normal(M,n):return [sum(M[j][i]*n[j] for j in range(3)) for i in range(3)]
def trace_cof(A):
    return sum(A[i][i]*A[j][j]-A[i][j]*A[j][i] for i,j in [(0,1),(1,2),(2,0)])
data=json.loads(Path(__file__).with_name("layers.json").read_text())
def test(U):
    K=I(U)/10000
    e=eye(I(1))
    A={-2:e,-1:eye(K)}
    F={}
    for m,(l,r,t,*ns) in enumerate(data):
        assert all(type(x)==int for x in [l,r,t,*ns]) and -2<=l<m and -2<=r<m
        assert len(ns)==3 and any(ns) and 0<t<10**9
        n=[I(x)/10**9 for x in ns]
        p=I(t)/10**9
        L,R=A[l],A[r]
        x,y=normal(L,n),normal(R,n)
        D=sum(v*((1-p)*u+p*w) for v,u,w in zip(n,x,y))
        Z=tab(lambda i,j:n[i]*(y[j]-x[j])/D)
        B=shift(e,1-p,Z)
        C=shift(e,-p,Z)
        G,H=prod(L,B),prod(R,C)
        A[m]=tab(lambda i,j:p*G[i][j]+(1-p)*H[i][j])
        F[m]=(l,r,p,B,C)
        for u,v in zip(normal(G,n),normal(H,n)):
            assert (u-v).a<=0<=(u-v).b
    # Sum minors directly at the conducting leaves.
    stack=[(m,e,I(1))]
    f=h=I(0)
    while stack:
        v,T,w=stack.pop()
        if v==-1:
            f=f+w
            h=h+w*trace_cof(T)
        elif v>=0:
            l,r,p,B,C=F[v]
            stack.extend(((l,prod(B,T),p*w),(r,prod(C,T),(1-p)*w)))
    print("rows",len(data),"k =",U,"/ 10000")
    box("fraction",f,20)
    h=h/3
    box("trace / 3",h,23)
    assert 0<f.a<=f.b<S
    return h
assert test(335275).a>0
assert test(335276).b<0
