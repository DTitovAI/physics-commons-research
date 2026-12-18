"""Replay with Python 3.12 and NumPy. Run with assertions enabled."""
import numpy as np
from math import factorial,pi
from fractions import Fraction as Q
from math import comb
from itertools import product
def coefficients(f,A,B,C,D,m=4,n=3):
    # Interpolate values by Newton forward differences, then convert to Bernstein.
    def transform(a):
        degree=len(a)-1
        mono=[Q(0)]*(degree+1)
        basis=[Q(1)]
        for k in range(degree+1):
            for i,v in enumerate(basis): mono[i]+=a[0]*v
            a=[y-x for x,y in zip(a,a[1:])]
            basis=[(degree*u-k*v)/(k+1) for u,v in zip([Q(0)]+basis,basis+[Q(0)])]
        return [sum(mono[i]*comb(j,i)/comb(degree,i) for i in range(j+1)) for j in range(degree+1)]
    x=[A+(B-A)*Q(i,m) for i in range(m+1)]
    y=[C+(D-C)*Q(j,n) for j in range(n+1)]
    return [transform(list(c)) for c in zip(*(transform([f(i,j) for i in x]) for j in y))]
def vals(r,s,a,b,h,F=Q(11,5),C=Q(519,500)):
    k=2*(1-r)
    w=1-b+h*r*r
    u=1-a
    ell=a*s+b*(1-s)
    m=(a+b)/2
    up=(m*m+a*a*s+b*b*(1-s))/(2*m)
    t=ell/(4*F)
    v=t+h*(s+k*(1-s))
    o=h*(1-k)
    det=t*v-o**2*s*(1-s)/4
    poly=4*(Q(999,1000)-F*up*C/2)*det-(v*(1-s)*u*u+t*s*w*w-o*u*w*s*(1-s))
    return det,poly

def bern_value(tables,x,y):
    def basis(n,z,i):
        return comb(n,i)*z**i*(1-z)**(n-i)
    return sum(tables[i][j]*basis(4,x,i)*basis(3,y,j)
               for i,j in product(range(5),range(4)))

def certificate():
    assert sum(Q(4**i,factorial(i)) for i in range(10)) == Q(153527,2835) > Q(1019,19)
    first=(Q(4,5),Q(7,10),Q(1,3),Q(0),Q(2,5))
    second=(Q(3,4),Q(7,10),Q(3,8),Q(2,5),Q(3,4))
    expected=((Q(89,2376),Q(575653,594000000)),
              (Q(329,15488),Q(31483431,574914560000)))
    for (a,b,h,A,B),target in zip((first,second),expected):
        tabs=[coefficients(lambda r,s:vals(r,s,a,b,h)[i],A,B,Q(0),Q(1))
              for i in (0,1)]
        low=tuple(min(min(row) for row in table) for table in tabs)
        assert low==target and min(low)>0
        # A second unisolvent grid, with different sample points.
        for i,j in product(range(5),range(4)):
            x,y=Q(2*i+1,10),Q(2*j+1,8)
            assert tuple(bern_value(T,x,y) for T in tabs)==vals(A+(B-A)*x,y,a,b,h)
        print('r range',str(A),str(B),'Bernstein minima',*map(str,low))
        # Direct construction of the matrix from the tangent and normal.
        for r in np.linspace(float(A),float(B),9):
            for theta in np.arange(64)*np.pi/32:
                n=np.array([np.cos(theta),np.sin(theta)])
                e=np.array([-n[1],n[0]])
                y=np.array([0.,1.])
                D=np.linalg.norm(e*np.array([float(a),float(b)]))
                C=np.eye(2)+(1-2*r)*np.outer(e,e)
                E=np.outer(y,C @ y)
                H=D/8.8*np.eye(2)+float(h)*(E+E.T)/2
                w=n*np.array([1-float(a),1-float(b)+float(h)*r*r])
                assert np.linalg.eigvalsh(H)[0]>0
                assert 1.1*D/np.tanh(2)+w @ np.linalg.solve(H,w)/4<.999
    # Negative control. Dropping directional work causes certificate failure.
    assert vals(Q(3,4),Q(1),second[0],second[1],Q(0))[1]<0
    print('Directional matrix tested. Omitting perpendicular work fails the certificate.')

def elasticity():
    for mu in [.5,1.,7.]:
        for lm in np.array([-.6666,-.3,0.,1.,6.,60.])*mu:
            d=(lm+2*mu)/mu
            A=(lm+2*mu)/(2*mu*(lm+mu))
            r=1/d
            Z=(2*mu/(lm+3*mu))*np.array([[lm+2*mu,-1j*mu],[1j*mu,lm+2*mu]])
            scaled=np.diag([1/(A*d),-1/A]) @ np.linalg.solve(Z,np.diag([d,1.]))
            assert np.allclose(scaled,[[1.,1j*r*r],[1j,-1.]],atol=1e-12,rtol=1e-12)
            assert abs(1/(mu*A)-2*(1-r))<1e-13
    print('Surface signs and transverse factor checked including negative lambda.')

def circles():
    angles=np.arange(4096)*(2*pi/4096)
    for s,r in [(0.,1.),(.375,.875),(.9,1.),(1.,.92),(1.,.5)]:
        pts=r-s*np.exp(1j*angles)
        avg=np.mean(pts/np.abs(pts)**2)
        assert abs(avg-(1/r if r>s else 0.))<1.e-12
    print('Two sides of the circular average and rim checked.')

def lines():
    # Integrate the line formula for p uniform on the unit disk and
    # q = sign(x_1) p e_1. Use the exact sign cut for each chord.
    m=2048
    s=-1+(np.arange(m)+.5)*2/m
    l=np.sqrt(1-s*s)
    P=np.sum(4*l*l)*(2/m)*pi
    M=0.
    for theta in (np.arange(m)+.5)*pi/m:
        u,v=np.cos(theta),np.sin(theta)
        cut=s*v/u
        M+=2*abs(u)*np.sum(np.maximum(l*l-cut*cut,0.))*(2/m)*pi/m
    assert abs(P-16*pi/3)<1.e-5 and abs(M-4*pi/3)<1.e-5
    print('Disk ratio from direct chord integration',round(M/P,7))
    # Uniform chord rank for a nonuniform distribution with a gap.
    u=(np.arange(1000)+.5)/1000
    x=np.sqrt(u)+1.2*(u>=.3)
    rank=np.mean(np.sign(x[:,None]-x[None,:]),axis=1)
    assert np.max(abs(rank-2*u+1))<1.e-14
    v=np.stack([np.sin(7*x),np.cos(7*x)],axis=1)
    for t in np.linspace(0.,2*pi,37):
        V=np.array([.75*np.cos(t),.7*np.sin(t)])
        D=np.linalg.norm(V)
        assert np.mean(rank*(v @ V))<=D*(.5/np.tanh(2)-np.sum(v.mean(axis=0)**2)/4)
    print('Nonuniform chord and line inequality checked.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    certificate()
    elasticity()
    circles()
    lines()
    print('Auxiliary checks only. Continuum existence requires proof review.')
