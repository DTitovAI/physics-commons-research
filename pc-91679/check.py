"""Independent finite-sector diagnostics. NumPy and SciPy. No Mellin kernel used."""
import math
import numpy as np
from scipy.linalg import solve

def build(n,T):
    j=np.arange(n)
    w=(j+.5)*math.pi/T
    pm=(-1.)**j
    signs=np.outer(pm,pm)*math.exp(-T)
    M=((1-signs)/(1+(w[:,None]-w)**2)
       -(1+signs)/(1+(w[:,None]+w)**2))/T
    return w,pm,M

def apex(nu,R,T,basis):
    # s=log(R/r). Expand v-W in orthonormal sine functions on (0,T).
    # Zero at s=0. Artificial Neumann condition for the correction at s=T.
    # The angular extension uses cosh(w*phi)/cosh(w*beta).
    beta=math.pi/(2*nu)
    w,pm,M=basis
    rhs=(math.sqrt(2/T)*nu*R**nu
         *(w-pm*nu*math.exp(-nu*T))/(nu**2+w**2))
    A=R*M+np.diag(w*np.tanh(w*beta))
    c=solve(A,rhs,assume_a='pos')
    seep=np.exp(-w*beta)
    return (R*math.exp(-T))**nu+math.sqrt(2/T)*np.dot(c,2*pm*seep/(1+seep**2))

def test():
    # Integer polynomial from the wall recurrence, normalized to leading term one.
    for n in range(1,33):
        beta=math.pi/(2*n)
        c=1.
        for j in range(n,0,-1):
            c*=j*math.sin(j*beta)/math.cos((j-1)*beta)
        assert abs(c/math.factorial(n)-1)<1.e-12
    print('Integer leading-term normalizations checked through 32')
    T=40
    a,b=build(384,T),build(768,T)
    print('nu R coarse fine Gamma R*(1-fine/Gamma) predicted_limit')
    for nu in (.65,.8,1.,1.35,1.5,2.):
        G=math.gamma(1+nu)
        pred=4*nu**3/(math.pi*(2*nu-1))
        for R in (32,128,512):
            u=apex(nu,R,T,a)
            v=apex(nu,R,T,b)
            print(f'{nu:.2f} {R} {u:.8f} {v:.8f} {G:.8f} {R*(1-v/G):.6f} {pred:.6f}')
if __name__=='__main__':
    test()
