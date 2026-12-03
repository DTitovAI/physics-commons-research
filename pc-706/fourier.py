"""Approximate Fourier centres for Wright cycles; floating point is used only to propose witnesses."""
import numpy as np
from scipy.optimize import root


def unpack(x):
    n=len(x)//2
    c=np.zeros(2*n+1,dtype=complex)
    c[n+1]=1
    c[n+2:]=x[2::2]+1j*x[3::2]
    c[:n]=c[n+1:][::-1].conj()
    return n,c


def residual(x,r):
    tau,omega=x[:2]
    n,c=unpack(x)
    shifted=c*np.exp(-1j*omega*np.arange(-n,n+1))
    k=np.arange(1,n+1)
    f=tau*c[n+1:]+(shifted[n+1:]+r*np.convolve(shifted,c)[2*n+1:3*n+1])/(1j*k)
    return np.column_stack([f.real,f.imag]).ravel()


def center(n,r,guess=None):
    if guess is None:
        guess=np.zeros(2*n)
        guess[:2]=[1,np.pi/2]
    sol=root(residual,guess,args=(r,),tol=1e-11)
    if max(abs(residual(sol.x,r)))>1e-10:
        raise RuntimeError(f"Failed to find a Fourier centre at {r}")
    return sol.x


if __name__=="__main__":
    for r in [.07,.09,.15,.25,.35,.45,.55,.65]:
        x=center(16,r)
        d=1e-5
        slope=(center(16,r+d,x)-center(16,r-d,x))/(2*d)
        n,c=unpack(x)
        print(r,"alpha",x[1]/x[0],"omega'",slope[1],"alpha'",(slope[1]*x[0]-x[1]*slope[0])/x[0]**2,
              "harmonic norm",2*np.sum(np.arange(2,n+1)*np.abs(c[n+2:])))
