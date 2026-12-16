"""Finite controls for examples.md. Python with NumPy."""
import numpy as np

def square(n):
    shift=np.eye(n,k=-1)
    x,y=np.kron(np.eye(n),shift),np.kron(shift,np.eye(n))
    return x,y,np.eye(n*n)

def rows(n,c=0.75):
    x,y,i=square(n)
    return np.block([[c*i+x,-16*y.T],[16*y,c*i+x.T]])

def isolated(n):
    x,y,i=square(n)
    d=np.block([[0*i,x.T],[x,0*i]])
    v=4*np.kron(np.eye(2),y)
    return np.block([[d,v.T],[v,-d]])

def weight(n):
    y,x=np.indices((n,n))
    return np.tile(np.exp2(x*(1-2*y/(n-1))).ravel(),2)

def weighted(h,n):
    w=weight(n)
    return h*w[:,None]/w[None,:]

def smin(h):
    return np.linalg.svd(h,compute_uv=False)[-1]

def shift_gap(n):
    return smin(0.75*np.eye(n)+np.eye(n,k=-1))

def test():
    for n in (2,3,5,7,9):
        h=rows(n)
        sv=np.linalg.svd(h,compute_uv=False)[::-1]
        ev=np.linalg.eigvals(h)
        assert np.max(abs(sv[:2]-shift_gap(n)))<1e-11
        assert sv[2]>.25-1e-10 and sv[1]<.75**n+1e-12
        assert np.min(abs(ev))>.125
        assert smin(weighted(h,n))>=.25-1e-11
        # Uncoupled horizontal shifts, including the zero-shift control.
        inds=np.r_[np.arange(n*(n-1),n*n),np.arange(n*n,n*n+n)]
        assert np.max(abs(np.linalg.eigvals(rows(n,0)[np.ix_(inds,inds)])))==0
        b=isolated(n)
        assert (abs(np.linalg.eigvalsh(b))<.5).sum()==4
    print("square sides 2,3,5,7,9: 2 singular branches, empty disk, 4 isolated modes OK")
    for n in (8,16,32,64):
        assert shift_gap(n)<=.75**n
        print("unpaired chain",n,"minimum singular value %.7g"%shift_gap(n))

if __name__=="__main__":
    test()
