"""Exact spot tests of Ricci in a stereographic chart. Python 3, no packages."""
from fractions import Fraction as Q
from itertools import product
from math import factorial

# Ordinary Taylor coefficients in increments of R,x,y through total order two.
zero=(0,0,0)
class Jet:
    def __init__(self,v):
        self.c=v if isinstance(v,dict) else {zero:Q(v)}
    def __add__(self,other):
        b=jet(other).c
        a=self.c
        return Jet({i:a.get(i,0)+b.get(i,0) for i in a.keys()|b.keys()})
    __radd__=__add__
    def __neg__(self):
        return self*(-1)
    def __sub__(self,other):
        return self+(-other)
    def __rsub__(self,other):
        return -self+other
    def __mul__(self,other):
        v={}
        for i,x in self.c.items():
            for j,y in jet(other).c.items():
                k=tuple(r+s for r,s in zip(i,j))
                if sum(k)<=2:
                    v[k]=v.get(k,0)+x*y
        return Jet(v)
    __rmul__=__mul__
    def inv(self):
        a=self.c[zero]
        z=(self-a)*(1/a)
        return (1-z+z*z)*(1/a)
    def der(self,*idx):
        if 0 in idx:
            return Q(0)
        k=tuple(idx.count(i) for i in (1,2,3))
        return self.c.get(k,Q(0))*factorial(max(k))

def jet(v):
    return v if isinstance(v,Jet) else Jet(v)
def var(i,x):
    return Jet({zero:Q(x),tuple(int(i==j) for j in range(3)):Q(1)})

I=range(4)
def inverse(g):
    h=[r+[Q(j==i) for j in I] for i,r in enumerate(g)]
    for i in I:
        k=next(k for k in range(i,4) if h[k][i])
        h[k],h[i]=h[i],h[k]
        h[i]=[v/h[i][i] for v in h[i]]
        for j in I:
            if j!=i:
                h[j]=[v-h[j][i]*w for v,w in zip(h[j],h[i])]
    return [r[4:] for r in h]

def ricci(x0,y0,a,s):
    R,x,y=var(0,1),var(1,x0),var(2,y0)
    b=(1+x*x+y*y).inv()
    w=1-s*R*R+s*s*R*R*R*R*2*x*b
    factor=4*b*b*w*w
    dx=[-a*R*y,0,1,0]
    dy=[ a*R*x,0,0,1]
    A=[[factor*(dx[i]*dx[j]+dy[i]*dy[j]) for j in I] for i in I]
    A[0][0]-=R*R
    A[0][1]=A[1][0]=Jet(1)
    def g(i,j,*D):
        return A[i][j].der(*D)
    G=[[g(i,j) for j in I] for i in I]
    H=inverse(G)
    def c(i,j,k,*D):
        return (g(i,k,j,*D)+g(i,j,k,*D)-g(j,k,i,*D))/2
    U={(i,j,k):sum(H[i][l]*c(l,j,k) for l in I) for i,j,k in product(I,repeat=3)}
    dH={(i,j,p):-sum(H[i][l]*g(l,m,p)*H[m][j] for l in I for m in I)
        for i,j,p in product(I,repeat=3)}
    def der(i,j,k,p):
        return sum(dH[i,l,p]*c(l,j,k)+H[i][l]*c(l,j,k,p) for l in I)
    def Ric(j,k):
        return sum(der(i,j,k,i)-der(i,j,i,k)+sum(
            U[i,i,l]*U[l,j,k]-U[i,k,l]*U[l,j,i] for l in I) for i in I)
    T=[[Ric(j,k) for k in I] for j in I]
    assert all(T[i][j]==T[j][i] for i,j in product(I,repeat=2))
    return G,T

def form(T,v,w):
    return sum(v[i]*T[i][j]*w[j] for i,j in product(I,repeat=2))

def positive(T):
    H=[v[:] for v in T]
    for i in range(len(T)):
        assert H[i][i]>0
        for j in range(i+1,len(T)):
            for k in range(i+1,len(T)):
                H[j][k]-=H[j][i]*H[i][k]/H[i][i]

def tests():
    points=[(Q(0),Q(0)),(Q(1),Q(0)),(Q(0),Q(1)),(Q(2,3),Q(-1,5))]
    for x,y in points:
        for a in [Q(0),Q(1,10),Q(-1,5)]:
            L=(0,1,0,0)
            N=(1,Q(1,2),a*y,-a*x)
            for s in [Q(0),Q(1,64),Q(1,1024),Q(1,2**20)]:
                G,T=ricci(x,y,a,s)
                assert form(G,L,L)==form(G,N,N)==0 and form(G,L,N)==1
                lam=form(T,L,N)
                H=[[T[i][j]-lam*G[i][j] for j in I] for i in I]
                if s:
                    # A positive definite shift certifies every null direction
                    # at this particular point and choice of parameters.
                    positive(H)
                    if not a and s==Q(1,2**20):
                        assert abs(form(T,L,L)/s-4)<Q(1,1000)
                        assert abs(form(T,N,N)/s-1)<Q(1,1000)
                else:
                    for v in (L,N):
                        assert all(sum(r[j]*v[j] for j in I)==0 for r in H)
                    positive([r[2:] for r in H[2:]])
    print("12 zero-scale tensors, both horizontal kernel lines and positive vertical remainder")
    print("36 nonzero-scale tensors, positive definite Ricci shift in exact arithmetic")
    print("Unrotated finite-difference checks of the two leading coefficients 4 and 1 passed")
    print("Samples only. The uniform small-parameter conclusion uses the proof.")

if __name__=='__main__':
    assert __debug__
    tests()
