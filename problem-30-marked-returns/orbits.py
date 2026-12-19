import numpy as np
from scipy.optimize import root
import ctypes as ct,sys,os
L=ct.CDLL(os.environ['HH_LIB'])
for f in (L.step,L.tangent):
    f.argtypes=[ct.c_double,ct.c_void_p,ct.c_int,ct.c_int]
    f.restype=None
def P(E,Y,n=1):
    A=np.array(Y,dtype=float,order='C',copy=True)
    L.step(E,A.ctypes.data,A.size//2,n)
    return A
def J(E,Y,n=1):
    A=np.zeros((*np.shape(Y)[:-1],6))
    A[...,:2]=Y
    L.tangent(E,A.ctypes.data,A.size//6,n)
    return A[...,:2],A[...,2:].reshape((*A.shape[:-1],2,2))
def fixed(E,z,n=1):
    def f(Z):
        y,B=J(E,Z,n)
        return y-Z,B-np.eye(2)
    sol=root(f,z,jac=True,tol=1.e-11)
    if np.linalg.norm(sol.fun)<2e-13:return sol.x
def points(E,period=1):
    v=np.linspace(-.96,.96,9)*np.sqrt(2*E)
    Z=[]
    for a in v:
        for b in v:
            if 2*E-a*a-b*b+2/3*a**3<.0001:continue
            z=fixed(E,[a,b],period)
            if z is None or any(np.linalg.norm(z-w)<1.e-6 for w in Z):continue
            Z.append(z)
            M=J(E,z,period)[1]
            print(' '.join('% .13f'%x for x in z),'trace, growth',np.trace(M),np.arccosh(max(1,abs(np.trace(M))/2)))
    return Z
if __name__=='__main__':
    for e in sys.argv[1:]:
        print(e)
        points(float(e))
