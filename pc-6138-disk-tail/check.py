"""Finite tests for the cell estimates. Run with assertions enabled."""
from math import sqrt, pi, acos, cos, sin
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.spatial import cKDTree

h = 0.01
a = sqrt(3)/2
alpha = acos((2*(1+h)**2-1)/2)
assert alpha > 2*pi/7
# Use sum of radial errors <=1e-4, so each radius is <=1.0001.
gap = 2*pi-5*acos((2*1.0001**2-1)/2)
rad = 1.0001/(2*cos(gap/2))
dist2 = max(u*u+v*v-2*u*v*cos(gap/2) for u in (1,1.2) for v in (1,1.0001))
assert rad < .60 and dist2 < 1
print('six-star margins',round(alpha-2*pi/7,6),round(rad,6),round(dist2,6))

def lattice(R):
    m = int(2*R)+2
    p,q = np.indices((2*m+1,2*m+1)).reshape(2,-1)-m
    X = np.column_stack((p+q/2,a*q))
    return X[(X**2).sum(1) <= R**2+1.e-10]

def defect(X):
    pairs = cKDTree(X).query_pairs(1+h,output_type='ndarray')
    r = np.linalg.norm(X[pairs[:,0]]-X[pairs[:,1]],axis=1)
    assert np.all(r >= 1-1.e-10)
    D = 6*len(X)-2*len(r)+2*np.sum(r-1)
    return D, -len(r)+np.sum((r-1)/h)

for n in [7,15,31,63]:
    X = lattice(n)
    D,E = defect(X)
    assert 0 < D < 18*sqrt(len(X))
    assert E+3*len(X) >= D/2-1.e-8
    print('disk N, defect, D/sqrt(N)',len(X),round(D),round(D/sqrt(len(X)),4))
# A translation leaves a disconnected component's defect fixed but changes diameter.
X = lattice(3)
assert abs(defect(np.vstack([X,X+[1000,0]]))[0]-2*defect(X)[0])<1.e-8

def rule(n):
    x,w = leggauss(n)
    return (x+1)/2, w/2

def hexagon(n):
    # One sector has base x=1/2 and side slopes +/-1/sqrt(3).
    z,w = rule(n)
    u,v = np.meshgrid(z,z)
    p = np.column_stack([u.ravel()/2,(u*(v-.5)/sqrt(3)).ravel()])
    b = (np.outer(w,w)*u/(2*sqrt(3))).ravel()
    blocks = []
    for t in np.arange(6)*pi/3:
        blocks.append(p@np.array([[cos(t),sin(t)],[-sin(t),cos(t)]]))
    return np.vstack(blocks),np.tile(b,6)

def kernel(r2,R):
    return np.maximum(1-r2/(R*R),0)**4

P,b = hexagon(18)
M = P.T@(b[:,None]*P)
assert abs(b.sum()-a)<1.e-13 and np.linalg.norm(b@P)<1.e-13
assert np.linalg.norm(M-np.eye(2)*5*a/72)<1.e-13
print('cell area and isotropic second moment',round(b.sum(),9),round(M[0,0],9))

# Check the shift average in (11) independently of a large patch.
for R in [1.,1.6,2.8]:
    Y = lattice(R+2)
    S = np.zeros(len(P))
    for y in Y:
        S += kernel(((P-y)**2).sum(1),R)
    q0 = a*kernel((Y**2).sum(1),R).sum()-pi*R**2/5
    avg = b@(a*S-pi*R**2/5)/a
    assert abs(avg)<1.e-7
    if R==1:assert abs(q0)>.2
    print('radius, single shift and cell average',R,round(q0,7),'%.2e'%avg)

# For small affine strains all cells in the observation area are full.
# The continuum integral is independent of the shift and cancels in the difference.
for R in (2,4,8):
    Z = lattice(40*R+4)
    for v in (1.e-11,1.e-8,1.e-5):
        Y = Z@np.array([[1+v,.3*v],[0,1+1.5*v]])
        # Exact full-star defect from the three opposite bond pairs.
        B = np.array([[1,0],[.5,a],[-.5,a]])@np.array([[1+v,.3*v],[0,1+1.5*v]])
        d = 2*np.sum(np.linalg.norm(B,axis=1)-1)
        e = d*np.count_nonzero((Y**2).sum(1)<=(40*R)**2)
        assert e>0
        mask=(Z**2).sum(1)<=(R+2)**2
        diff=[]
        for u in np.array([[0,0],[.4,.1],[-.6,.8]]):
            r1=((Y[mask]-u)**2).sum(1)
            r2=((Z[mask]-u)**2).sum(1)
            diff.append(abs(a*np.sum(kernel(r1,R)-kernel(r2,R))))
        assert max(diff)<e
    print('interior shift and strain diagnostics passed, R',R)

# Two-variable cancellation with clipped Voronoi cells on a nonlattice example.
# Angular midpoint and radial Gaussian nodes, separately on each cell.
def cells(X):
    n=160
    t=(np.arange(n)+.5)*2*pi/n
    v=np.column_stack([np.cos(t),np.sin(t)])
    r,w=rule(6)
    Y=[]; weights=[]
    for x in X:
        extent=np.ones(n)
        for d in X-x:
            if d@d>0:
                extent=np.minimum(extent,(d@d)/(2*np.maximum(v@d,1.e-15)))
        Y.append(x+(v[:,None,:]*extent[:,None,None]*r[None,:,None]).reshape(-1,2))
        weights.append((2*pi/n*extent[:,None]**2*(r*w)).ravel())
    return np.vstack(Y),np.concatenate(weights)

def integrate(U,V,w):
    from scipy.spatial.distance import cdist
    return np.concatenate([kernel(cdist(u,V,'sqeuclidean'),1.75)@w for u in np.array_split(U,max(1,len(U)//140))])
X=np.array([[0.,0.],[1.005,0.],[.46,1.02],[3.1,1.2]])
Y,w=cells(X)
m=np.ones(len(X))*a
aa=m@integrate(X,X,m)
cc=w@integrate(Y,Y,w)
d0=m@(integrate(X,X,m)-integrate(X,Y,w))
d1=w@(integrate(Y,X,m)-integrate(Y,Y,w))
assert abs(aa-cc-d0-d1)<1.e-10
assert abs(aa-cc-2*d0)>.05 and abs(d1)>.05
print('two variables, errors of omitting second and doubling first',round(abs(d1),6),round(abs(aa-cc-2*d0),6))
