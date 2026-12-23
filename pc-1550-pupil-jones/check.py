"""Deterministic Maxwell pupil tests. Run with python3 -I -B check.py and NumPy."""
from itertools import product
import numpy as np

def check(flag):
    if not flag:
        raise ArithmeticError("control failed")

def same(x, y, tol=2e-11):
    check(np.max(np.abs(x-y)) < tol)

def adj(a):
    return a.conj().swapaxes(-1, -2)

def grid(a, b, order):
    x, w = np.polynomial.legendre.leggauss(order)
    return a+(b-a)*(1+x)/2, w*(b-a)/2

def pupil(t, p):
    r = np.sqrt(1-t*t)
    n = np.stack([r*np.cos(p), r*np.sin(p), t], axis=-1)
    q = n[..., :2, None]
    B = np.concatenate((np.eye(2)-q@adj(q)/(1+t[..., None, None]),
                        -adj(q)), axis=-2)
    return n, B

swap = np.eye(3)[[2,1,0]]
pol = np.diag([0.,0.,1.])
pts = np.array([[0.,0.,0.],[.84,-.63,1.3],[-1.14,.34,2.02]])
def fields(n, a, weights):
    n = n.reshape(-1,3)
    a = a.reshape(-1,3,a.shape[-1])
    H = np.cross(n[:,None,:], a.transpose(0,2,1)).transpose(0,2,1)
    same(np.sum(a*n[:,:,None],axis=1),0)
    return np.einsum('ip,ijk->pjk', np.exp(1j*n@pts.T)*weights.reshape(-1,1),
                     np.concatenate((a,H),axis=1))

def direct(c, G):
    t, w = grid(c,1.,52)
    t, p = np.meshgrid(t, np.arange(96)*2*np.pi/96,indexing='ij')
    n, _ = pupil(t,p)
    P = np.eye(3)-n[...,None]@n[...,None,:]
    return fields(n,(P/np.sqrt(G))@swap,np.repeat(w/((1-c)*96),96))

def cap(c):
    m = (1+c+c*c)/3
    G = np.array([(1+m)/2]*2+[1-m])
    t0, dt = grid(c,np.sqrt(m),40)
    u0 = (np.sqrt(12*m-3*t0*t0)-t0)/2
    j = (2*t0+u0)/(2*u0+t0)
    same(t0*t0+j*u0*u0, m*(1+j))
    check(np.max(np.abs((t0*t0+u0*u0)/2-m))>1e-4)
    p0, dp = grid(0.,2*np.pi/3,24)
    p = np.tile(np.tile(p0[:,None]+2*np.pi*np.arange(3)/3,2),(len(t0),1))
    t = np.repeat(np.repeat(np.stack([t0,u0],axis=1),3,axis=1),len(p0),axis=0)
    w = np.repeat(np.repeat(np.stack([1/(1+j),j/(1+j)],axis=1)/3,3,axis=1),len(p0),axis=0)
    d = np.outer(dt*3*(1+j),dp).ravel()/(2*np.pi*(1-c))
    same(d.sum(),1.)
    n, B = pupil(t,p)
    M = (np.sqrt(w)[:,:,None,None]*B).transpose(0,2,1,3).reshape(-1,3,12)
    same(M@adj(M),np.diag(G))
    W = adj(M)/np.sqrt(G)
    C = np.eye(12)+W@(swap-np.eye(3))@adj(W)
    J = (np.sqrt(G)[:,None]*swap)/np.sqrt(G)
    A = np.eye(12)+W@(pol-np.eye(3))@adj(W)
    same(adj(C)@C,np.eye(12))
    same(A@A,A)
    same(A@W,W@pol)
    same(M@C,J@M)
    ones = (np.sqrt(w)[:,:,None,None]*np.eye(2)).reshape(-1,12,2)
    inputs = np.concatenate((W,ones),axis=-1)
    out = C@inputs
    same(adj(out)@out,adj(inputs)@inputs)
    transmitted = B@out.reshape(len(w),6,2,5)/np.sqrt(w)[:,:,None,None]
    eh = fields(n,transmitted,w*d[:,None])
    same(eh[:,:,:3],direct(c,G))
    same(eh[0,:3,:3],np.diag(np.sqrt(G))@swap)
    same(eh[0,:3,3:],J[:,:2]*(3+c)/4)
    if c==.5:
        same(G,[19/24,19/24,5/12])
        check(np.linalg.norm(eh[1,:3,0]-eh[0,:3,0])>.01)
        print("c=0.5 uniform x,y -> focus z,y amplitudes %.8f %.8f" %
              (eh[0,2,3].real,eh[0,1,4].real))
        print("off-axis x-bright -> |E| %.8f |ZH| %.8f" %
              (np.linalg.norm(eh[1,:3,0]),np.linalg.norm(eh[1,3:,0])))

def rigid():
    O = np.array([np.diag([a,b,1])@np.roll(np.eye(3),r,axis=0)
                  for r,a,b in product(range(3),[-1,1],[-1,1])])
    L = O.reshape(12,9).T/2
    same(L@L.T,np.eye(9))
    def lift(J):
        return np.eye(12)+L.T@np.kron(J-np.eye(3),np.eye(3))@L
    C = lift(swap)
    same(C.T@C,np.eye(12))
    same(lift(pol)@lift(pol),lift(pol))
    same(L@C,np.kron(swap,np.eye(3))@L)
    check(np.max(np.abs(L[:,:-1]@L[:,:-1].T-np.eye(9)))>.2)
    rng=np.random.default_rng(1550)
    for _ in range(32):
        v = np.array([4.,5.,6.])/np.sqrt(77)+rng.uniform(-.004,.004,3)
        v /= np.linalg.norm(v)
        n = O@v
        check(np.min(n[:,2])>.4)
        P = np.eye(3)-n[...,None]@n[...,None,:]
        same(P.mean(axis=0),2*np.eye(3)/3)
        a = (P@(rng.normal(size=(12,3,1))+1j*rng.normal(size=(12,3,1))))[:,:,0]
        def apply(x):
            return np.einsum('ijk,ik->ij',O,C@np.einsum('ijk,ij->ik',O,x))
        b = apply(a)
        same(np.sum(n*b,axis=1),0)
        same(np.linalg.norm(b),np.linalg.norm(a))
        same(b.sum(axis=0),swap@a.sum(axis=0))
        for i in range(3):
            same(apply(P[:,:,i]),P[:,:,2-i])

if __name__=='__main__':
    for c in (.2,.5,.9):
        cap(c)
    rigid()
    print("finite checks passed: 3 caps, 2880 groups, 32 rigid-patch groups, 2 negative controls")

