"""Floating-point test of Theorem 2 using finite arcs. No quadrature grid."""
from cmath import exp,phase
from math import pi,sin
from itertools import product
if not __debug__:raise ValueError("assertions required")
d=.03
K=3.25
D=K*d
low=(1-D)**2/(1+d*d)
eta=200/303
s=1-eta
b=s/eta
plus,minus,miss=(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)

def h(z):return 1/(1+abs(z)**2)
def click(t):return (t,0.,1-t)
def L(q,A,B):
    def core(z):return abs(z)<=K*q
    def r(z):return d*abs(z)/q
    def active(i):return plus if not core(i) else miss
    def G(i,j):return h(i)*h(j)*abs(1+i*j/q)**2
    yield .5,[click(h(i)*(1-pi*r(i))) if core(i) else plus for i in A],[
            click(h(j)) if core(j) else miss for j in B]
    # On each arc all row sign bits are fixed. Average the linear
    # column responses on that arc before sampling independently.
    angles=sorted(set((phase(i)+a*pi/2)%(2*pi) for i in A if core(i) for a in (-1,1)) | {0.,2*pi})
    for x,y in zip(angles,angles[1:]):
        mid=(x+y)/2
        v=exp(1j*mid)
        u=v*sin((y-x)/2)/((y-x)/2)
        yield D*(y-x),[click(h(i)*r(i)/D*((v*i.conjugate()).real>0)) if core(i) else plus
                for i in A],[click(h(j)*(1+(u*j).real/d)/2) if core(j) else miss for j in B]
    yield D**2/2,[click(h(i)*(r(i)/D)**2) if core(i) else plus for i in A],[
            click(h(j)*(abs(j)/d)**2) if core(j) else miss for j in B]
    pad=low-(.5+pi*D)
    yield pad,[active(i) for i in A],[click(h(j)*(pad-D**2*(abs(j)/d)**2/2)/pad)
            if core(j) else miss for j in B]
    for t,j in enumerate(B):
        if not core(j):continue
        w=max([0.]+[G(i,j)-low*h(j) for i in A if not core(i)])
        if w>0:
            yield w,[miss if core(i) else click((G(i,j)-low*h(j))/w) for i in A],[
                     plus if t==a else miss for a in range(len(B))]

def test(q,A,B):
    X,Y=range(len(A)),range(len(B))
    blocks=list(L(q,A,B))+[(w,g,f) for w,f,g in L(q,B,A)]
    def row(i):return h(i)*(1+abs(i/q)**2)
    def G(i,j):return h(i)*h(j)*abs(1+i*j/q)**2
    for x,y in product(X,Y):
        if abs(A[x])>K*q and abs(B[y])>K*q:
            blocks.append((G(A[x],B[y]),[plus if i==x else minus for i in X],
                           [plus if i==y else minus for i in Y]))
    tol=1e-11
    for w,f,g in blocks:
        assert w>=0 and all(min(v)>=-tol and abs(sum(v)-1)<tol for v in f+g)
    worst=0
    for x,y in product(X,Y):
        pp=G(A[x],B[y])
        tab=[[sum(w*f[x][a]*g[y][j] for w,f,g in blocks) for j in range(3)] for a in range(3)]
        worst=max(worst,abs(tab[0][0]-pp))
        assert worst<tol*max(1.,pp)
        for z,m,k in [(A[x],tab[0][1],tab[0][2]),(B[y],tab[1][0],tab[2][0])]:
            assert m+pp <= row(z)*(1+tol) and k<=b*row(z)*(1+tol)
    assert eta*q*q/(1+q*q)*sum(map(row,A+B))<=s*s
    print("q",q,"finite blocks",len(blocks),"max double-plus error in scaled units",format(worst,'.2g'))

for q in (.095,.03,.009,.004,.0009,.00001):
    def menu(ang):
        rad=[0.,d,min(q,d),min(K*q,d),d/2,min(6*q,d),min(q/d,d),d*.99]
        return [r*exp(1j*(ang+k*1.174)) for k,r in enumerate(rad)]
    test(q,menu(.334),menu(1.47))
