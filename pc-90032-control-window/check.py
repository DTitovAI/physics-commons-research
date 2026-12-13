"""Numerical diagnostics only. NumPy, no external data.
The small-delta tests use the unexpanded contour and the first pair of images.
"""
import numpy as np
import sys
def nodes(lo,hi,n):
    a,g=np.polynomial.legendre.leggauss(n)
    return (a+1)*((hi-lo)/2)+lo,g*((hi-lo)/2)
fine=len(sys.argv)>1 and sys.argv[1]=='fine'
n=72 if fine else 50
X,W=np.vstack((nodes(0.,1.,n),nodes(1.,28.,n))).reshape(2,2,n).transpose(1,0,2).reshape(2,2*n)
R=np.sqrt(W)
w,g=nodes(-5.,5.,360 if fine else 260)
p=w-1j*(.47 if fine else .58)
g=g/(2*np.pi)
e=np.exp(-1j*np.outer(X,p))
def real(a):
    if np.max(abs(a.imag))>1.e-8: raise ArithmeticError('lost conjugate symmetry')
    return a.real
def mat(a):
    return real(e@(a[:,None]*e.T))*np.outer(R,R)
def airy(b):
    mult=g*np.exp(-1j*(4*p**3+p*b))
    K=mat(mult)
    dK=mat(-1j*p*mult)
    k=real(e@mult)*R
    M=K@K
    lam,f=np.linalg.eigh(M)
    f=f[:,-1]
    lam=lam[-1]
    d=(k@f)**2
    y=K@f
    acc=((X[:,None]+X[None,:]+b)*K/12)@f
    J=(X*y)@acc
    if np.linalg.norm(K@dK+dK@K+np.outer(k,k))>1e-9:
        raise ArithmeticError('Gram derivative')
    if np.linalg.norm(acc-mat(-p**2*mult)@f)>1e-9:
        raise ArithmeticError('Airy equation')
    F=lam/(1-lam)
    G=-((3.5+4*F)*d+2*J)/(1-lam)
    shift=G*(1-lam)**2/d
    return F,G,shift,M,k,f,d,J
def direct(b,delta):
    # A horizontal contour with a different depth from that in the proof.
    # Both frequencies and the state variable have been rescaled.
    r=.5j+delta*p
    q=np.sqrt(.5+r*r)
    v=-1j*p-delta*p**2
    a=g*(r/(1j*q))*np.exp((q+1j*r-2*(r*r+.25))/delta**3+b*v)
    t=np.exp(X[:,None]*v)
    state=e-np.exp(X[:,None]*(1j*p-1/delta))
    P=real(state@(a[:,None]*t.T))*np.outer(R,R)
    Q=real(t@((a*(1-2j*delta*p))[:,None]*t.T))*np.outer(R,R)
    M=P.T@P
    H=Q.T@Q
    u,z=np.linalg.eigh(H)
    if max(u)>=1: raise ArithmeticError('tail')
    Z=z/np.sqrt(1-u)
    return np.linalg.eigvalsh(Z.T@M@Z)[-1],M,H
for b in [-3.,0.,3.]:
    F,G,s,M,k,f,d,J=airy(b)
    print('b=%g  limit=%.10f  slope_cost_squared=%.10f  time_coefficient=%.9f'%(b,np.sqrt(F),G,s))
    print('delta      (cost^2-F)/delta    normalized_residual    P_Gram_slope   Q_Gram_slope')
    prev=None
    for delta in (.04,.02,.01,.005,.0025):
        value,A,H=direct(b,delta)
        x=(value-F)/delta
        errors=np.abs([x-G,(f@(A-M)@f)/delta+3.5*d+2*J,(f@(H-M)@f)/delta+4*d])
        print('%.4f   % .10f  % .9f  % .9f  % .9f'%(delta,x,(x-G)/delta,(f@(A-M)@f)/delta,(f@(H-M)@f)/delta))
        if prev is not None and np.any(errors>.70*prev): raise ArithmeticError('refinement')
        prev=errors
    v=direct(b+.0025*s,.0025)[0]
    if abs(v-F)>abs(.0025*G)*.04: raise ArithmeticError('inverse law')
print('Numerical diagnostics passed')
