"""Construct the finite kagome Bogoliubov strip and inspect eigenbranches."""
from functools import lru_cache
import numpy as np
from scipy.linalg import eig


def matrices(p,rows=12):
    v=np.exp(1j*np.pi*p)
    base=np.array([[6,-1,-(1+v**-2)],[-1,6,-1],[-(1+v*v),-1,6]],complex)
    link=np.zeros((3,3),complex)
    link[0,1]=-v.conjugate()
    link[2,1]=-v
    shift=np.diag(np.ones(rows-1),1)
    a=np.kron(np.eye(rows),base)+np.kron(shift,link)+np.kron(shift.T,link.conj().T)
    d=np.diag(4*np.tile(np.exp(2j*np.pi*np.arange(3)/3),rows))
    h=np.block([[a,d],[d.conj(),a]])
    j=np.r_[np.ones(3*rows),-np.ones(3*rows)]
    return h,j


@lru_cache(maxsize=3000)
def spectrum(p,rows=12):
    h,j=matrices(p,rows)
    e,v=eig(j[:,None]*h,overwrite_a=True,check_finite=False)
    assert abs(e.imag).max()<3e-8
    ix=np.argsort(e.real)[3*rows:]
    e,v=e.real[ix],v[:,ix]
    density=(abs(v[:3*rows])**2+abs(v[3*rows:])**2).reshape(rows,3,-1).sum(axis=1)
    return e,density[:2].sum(axis=0),density[-2:].sum(axis=0)


if __name__=='__main__':
    lo,hi=3.,(np.sqrt(105)-3)/2
    for p in np.linspace(0,1,101):
        e,l,u=spectrum(p)
        row=[(i,round(float(x),5),round(float(l[i]),3),round(float(u[i]),3))
             for i,x in enumerate(e) if lo-.015<x<hi+.015]
        if row:
            print(f'{p:.3f}',row)
