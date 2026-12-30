"""Finite examples of the square-root transport coupling. Python 3 + NumPy."""
import numpy as np
from math import sin,pi
from itertools import product

def copies(x,p,M):
    shifts=2*pi*np.array(list(product(range(M),repeat=2)))
    return ((x[:,None]+shifts)/M).reshape(-1,2),np.repeat(p/M**2,M**2)

def trial(name,x,p,y,q,n,M,tight=False):
    x,p=copies(x,p,M)
    y,q=copies(y,q,M)
    K=n*M
    assert K%2==0
    R=K//2-1
    nodes=np.array([(i,j) for i in range(-R,R+1) for j in range(-R,R+1)
                    if abs(i)+abs(j)<=R])
    i,j=nodes.T
    h=np.cos(pi/K*(i+j))*np.cos(pi/K*(i-j))
    h=h/np.linalg.norm(h)
    window=dict(zip(map(tuple,nodes),h))
    for (i,j),b in window.items():
        t=sum(window.get((i+u,j+v),0.) for u,v in ((1,0),(-1,0),(0,-1),(0,1)))
        assert abs(t-4*np.cos(pi/K)**2*b)<1e-12
    idx=np.array([(i,j) for i in range(1-K,K) for j in range(1-K,K) if abs(i)+abs(j)<K])
    assert np.max(np.abs(p@np.exp(1j*x@idx.T)-q@np.exp(1j*y@idx.T)))<1e-11
    A=np.sqrt(p[:,None])*np.exp(1j*x@nodes.T)*h
    B=np.sqrt(q[:,None])*np.exp(1j*y@nodes.T)*h
    assert np.max(np.abs(A.conj().T@A-B.conj().T@B))<1e-12
    # Stacking the two feature arrays gives the same right Gram operator.
    u,s,_=np.linalg.svd(np.vstack((A,B))/np.sqrt(2),full_matrices=False)
    T=2*(u[:len(x)]*s)@u[len(x):].conj().T
    coupling=abs(T)**2
    assert max(abs(coupling.sum(axis=1)-p))<1e-11
    assert max(abs(coupling.sum(axis=0)-q))<1e-11
    gaps=x[:,None]-y
    chord=(coupling*(4*np.sin(gaps/2)**2).sum(axis=2)).sum()
    assert chord<=4*sin(pi/K)**2+1e-10
    projected=(coupling*(np.angle(np.exp(1j*M*gaps))**2).sum(axis=2)).sum()
    upper=(pi*sin(pi/K)/sin(pi/(2*M)))**2
    assert projected<=upper+1e-9
    if tight:
        assert abs(projected-pi**2)<1e-9 and abs(chord-4*sin(pi/K)**2)<1e-9
    print(name,"n",n,"M",M,"window",len(h),"rank",int((s>1e-10).sum()),"PASS")

x=pi*np.array([[0.,0.],[1.,1.]])
y=pi*np.array([[0.,1.],[1.,0.]])
p=np.array([.5,.5])
for M in (2,4,6):
    trial("opposite diagonals",x,p,y,p,2,M,True)
for n in (3,4,5):
    # The k2=0 moments below n agree. The second coordinate is fixed on
    # the moving part, and a common two-atom component couples the coordinates.
    z=np.column_stack((np.arange(n)*2*pi/n,np.ones(n)*.41))
    x=np.vstack((z,[[.2,1.8],[1.,2.1]]))
    y=x.copy()
    y[:n,0]+=.51*pi/n
    p=np.array([.6/n]*n+[.11,.29])
    trial("correlated atoms",x,p,y,p,n,2)
grid=2*pi*np.array(list(product(range(7),repeat=2)))/7
p=(1+.73*np.cos(2*grid[:,0]+2*grid[:,1])+.13*np.sin(grid[:,0]-grid[:,1]))/49
q=(1-.51*np.cos(2*grid[:,0]+2*grid[:,1])+.13*np.sin(grid[:,0]-grid[:,1]))/49
trial("correlated grid",grid,p,grid,q,4,2)
