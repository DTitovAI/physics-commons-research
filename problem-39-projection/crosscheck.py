"""Independent diagnostic, not used to certify the theorem. Requires NumPy."""
import numpy as np
from numpy.polynomial import Chebyshev as Ch, Legendre as Le
import re
from pathlib import Path

pi=np.pi
k=2*pi/1.659
txt=Path('proof.md').read_text()
coef=np.array(list(map(int, re.search(r'~~~text\n([^~]+)~~~',txt.replace(chr(96)*3,'~~~')).group(1).split())))*1e-9
assert len(coef)==24
f=Le(coef*np.where(np.arange(len(coef))%2==0,1,1j))*Le([2/3,0,-2/3])**2

def run(n,nodes):
    x,w=np.polynomial.legendre.leggauss(nodes)
    w=w/2
    y=x/2
    # Chebyshev polynomials corrected by the two lowest same-parity polynomials.
    def clamped(j):
        i=j%2
        u=((j+4)**2-i*i)/((i+2)**2-i*i)
        return (Ch.basis(j+4)-u*Ch.basis(i+2)+(u-1)*Ch.basis(i)) / (j+4)**2
    basis=[clamped(j) for j in range(n)]
    F,A,H=[np.array([p.deriv(r)(x)*(2**r) for p in basis]) for r in range(3)]
    def bil(a,b):return (a*w)@b.T
    def eigmaxes(nh,R,weight):
        z=nh*k
        d=bil(H,H)+2*z*z*bil(A,A)+z**4*bil(F,F)
        m=bil(A,A)+z*z*bil(F,F)
        u=bil(A*weight,F)
        p=-1j*z*(u-u.T)/2
        L=np.linalg.cholesky(m)
        J=np.linalg.inv(L)
        return np.linalg.eigvalsh(J@(p-d/R)@J.T)
    print("wall dimension",n,"quadrature",nodes)
    for R in (500.88,500.89):
        vals=[-(np.arange(1,20)*pi)**2/R]
        for j in range(1,8):
            vals.append(np.repeat(eigmaxes(j,R,1),2))
        l41=np.sort(np.concatenate(vals))[-41]
        assert abs(l41-(-.755749533 if R<500.885 else -.755736631))<2e-8
        print("Re %.2f lambda41 %.8f"%(R,l41))
    q=1-2*.63536*np.cos(pi*x)+2*(.755749-.63536)*np.cos(2*pi*x)
    mu=max(eigmaxes(j,500.88,q)[-1] for j in range(1,8))
    assert mu<-8e-7
    print("penalized maximum, seven positive harmonics %.9f"%mu)
    # Physical grid, averaging in x. Here theta is the horizontal phase.
    theta=np.arange(24)[:,None]*2*pi/24
    z=np.sqrt(2)*np.exp(1j*theta)
    X=(z*(2*f.deriv()(x))).real
    Y=(-1j*k*z*f(x)).real
    Xx=(1j*k*z*(2*f.deriv()(x))).real
    Xy=(z*(4*f.deriv(2)(x))).real
    Yx=(k*k*z*f(x)).real
    Yy=-Xx
    def avg(v):return np.mean(v,axis=0)@w
    growth= -avg(X*Y)-avg(Xx**2+Xy**2+Yx**2+Yy**2)/500.89
    assert abs(growth-.1223959031)<2e-10
    stress=max(abs(2*avg(np.cos(j*pi*(y+.5))*X*Y)) for j in range(1,201))
    assert abs(stress-.1619508647)<2e-10
    assert growth-.755737*stress>3.e-6
    print('growth %.9f max shear %.9f'%(growth,stress))
    # Compare direct convection and the integrated second-harmonic identity.
    ratio=0.
    for p in basis:
        for phase in [1,-1j]:
            j=phase*np.exp(2j*theta)
            g=phase*p(x)
            gp=phase*2*p.deriv()(x)
            gpp=phase*4*p.deriv(2)(x)
            ax=(j*(2*p.deriv()(x))).real
            ay=(-2j*k*j*p(x)).real
            direct=-avg(ax*(X*Xx+Y*Xy)+ay*(X*Yx+Y*Yy))
            reduced=.5*(1j*k*(4*f(x)*f.deriv(2)(x)-4*f.deriv()(x)**2)*gp.conj()).real@w
            assert abs(direct-reduced)<2e-9
            strain=np.max(np.maximum(2*k*np.abs(gp),np.abs(gpp+4*k*k*g)/2))
            ratio=max(ratio,abs(direct)/strain)
    assert ratio<.158
    print('second-harmonic identities passed',2*n)

run(24,160)
run(36,224)
