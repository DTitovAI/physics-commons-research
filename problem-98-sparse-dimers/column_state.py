"""SU(2)-covariant spin-one variational tensors, using real quaternions.

In the Cartesian basis the Heisenberg bond is swap - |Omega><Omega|,
Omega = |xx> + |yy> + |zz>.  Nearest-neighbor invariant filters on blocks
preserve covariance. The virtual dimension is two.
"""
from fractions import Fraction
import numpy as np


def multiply(a,b):
    a0,a1,a2,a3=np.moveaxis(a,-1,0)
    b0,b1,b2,b3=np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,
                     a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1,
                     a0*b3+a1*b2-a2*b1+a3*b0],axis=-1)


def aklt(n,dtype):
    one_site=np.eye(4,dtype=dtype)[1:]
    a=one_site
    for _ in range(1,n):
        a=multiply(a[...,None,:],one_site)
    return a


def act(a,i):
    x=np.moveaxis(a,(i,i+1),(0,1))
    y=x.swapaxes(0,1).copy()
    trace=x[0,0]+x[1,1]+x[2,2]
    for j in range(3):
        y[j,j]-=trace
    return np.moveaxis(y,(0,1),(i,i+1))


def energy(a):
    n=a.ndim-1
    r=(a*a).sum()
    internal=sum((a*act(a,i)).sum() for i in range(n-1))
    final=a.reshape(-1,3,4)
    first=a.reshape(3,-1,4)
    sign=np.array([1,-1,-1,-1])
    # Contract each block from its exterior end. Tr(AB)/2 = scalar(ab).
    left=np.array([[multiply(final[:,j]*sign,final[:,i]).sum(axis=0)
                    for i in range(3)] for j in range(3)])
    right=np.array([[multiply(first[i],first[j]*sign).sum(axis=0)
                     for j in range(3)] for i in range(3)])
    def rho(i,j,k,l):
        return (left[k,i]*right[j,l]*sign).sum()
    bridge=sum(rho(i,j,j,i)-rho(i,i,j,j) for i in range(3) for j in range(3))
    divide=lambda x,y:Fraction(int(x),int(y))
    return divide(internal*r+bridge,n*r*r),divide(bridge,r*r)


def column_energies():
    # Check the bridge contraction against the full open four-spin density.
    small = aklt(2, object)
    small = 3*small - act(small, 0)
    doubled = multiply(small[:, :, None, None, :], small[None, None, :, :, :])
    norm = int((doubled*doubled).sum())
    central = Fraction(int((doubled*act(doubled,1)).sum()), norm)
    outer = Fraction(int((doubled*act(doubled,0)).sum()), norm)
    assert energy(small) == ((outer+central)/2,central)
    a = aklt(8, object)
    assert energy(a) == (Fraction(-4, 3), Fraction(-4, 3))
    for i in (0, 2, 4, 6):
        a = act(a, i)
    for i in (1, 3, 5):
        a = 4*a - act(a, i)
    for i in (0, 2, 4, 6):
        strength = 13 if i in (0, 6) else 2
        a = 100*a + strength*act(a, i)
    return energy(a)
