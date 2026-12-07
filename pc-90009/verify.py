"""Rational checks and finite-matrix diagnostics for PC-90009."""
from fractions import Fraction as F
import math
import numpy as np
from scipy.linalg import solve

q,s,g,c,d,M=F(1,2), F(1,4), F(1,5), F(3,5), F(4,5), F(128)
a,b=(1+q+g)/2,(1-q-g)/2
assert c*c+d*d==1 and a+b==1 and a-b-g==q
assert 0<g<s<1-q and 4*a*b+g*g<1
R=M/(c*M-s-c)
assert 0<R<2 and (4+2*c)/M < g-c*s
print('rational stability test: |w| <=',R,'< 2 if Re(w)<=s')
print('contradiction: upper bound', (4+2*c)/M, '< lower bound', g-c*s)
# P_delta(x)=(1+q+delta)x^2-2delta x-(1-q-delta)
def P(x,delta):return (1+q+delta)*x*x-2*delta*x-(1-q-delta)
assert P(F(11,20),g)<0<P(F(11,20),s)
print('P_gamma(11/20) =',P(F(11,20),g),'  P_s(11/20) =',P(F(11,20),s))
q,s,g,c,d,M,a,b=map(float,(q,s,g,c,d,M,a,b))
def rate(delta):
    return math.log((1+q+delta)/(delta+math.sqrt(1-q*q-2*q*delta)))
print('alpha_2(example) = %.12f   scalar optimum = %.12f   limiting upper bound = %.12f'%(rate(g),rate(s),rate(0.)))
U=np.array([[c,-d],[d,c]])
A=U @ np.diag([a,0])
B=U @ np.diag([b,0])
C=U @ np.diag([-1j*g,-1j*M])
def norm(X): return np.linalg.norm(X,ord=2)
assert abs(norm(A)+norm(B)-1)<1e-14
z=np.exp(1j*np.linspace(0,2*np.pi,4097))[:,None,None]
symbol=A*z+B/z+C
gap=np.linalg.svd(symbol,compute_uv=False)[:,-1].min()
arg=np.unwrap(np.angle(np.linalg.det(symbol)))
wind=(arg[-1]-arg[0])/(2*np.pi)
print('4096 mesh intervals: min singular value %.12f   winding %.8f'%(gap,wind))
assert abs(gap-q)<1e-12 and abs(wind-1)<1e-12
for L in [2,3,4,7,10,13,16]:
    H=np.kron(np.eye(L),C)+np.kron(np.eye(L,k=1),A)+np.kron(np.eye(L,k=-1),B)
    growth=np.linalg.eigvals(H).imag.max()
    I=np.eye(L*2)
    cols=solve(H,I[:,[0,1,-2,-1]])
    G=max(norm(cols[:2,-2:]),norm(cols[-2:,:2]))
    prev,last=1.,-1j*g
    for _ in range(2,L+1):prev,last=last,-1j*g*last-a*b*prev
    theory=a**(L-1)/abs(last)
    assert growth<=-s and abs(G/theory-1)<1e-9
    print('L=%2d   max Im=%.8f  G=%.9g   rel.err=%.3g'%(L,growth,G,abs(G/theory-1)))
r=(g+math.sqrt(g*g+4*a*b))/(2*a)
t=b/(a*r)
for L in (100,1000,10000):
    scaled=(-math.log(a)+math.log(r+t)-(L+1)*math.log(r)-math.log(abs(1-(-t/r)**(L+1))))/L
    print('L=%5d  log(G)/L via roots=%.11f'%(L,scaled))
assert abs(scaled-rate(g))<.0001
