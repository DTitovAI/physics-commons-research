"""Reproduce the finite diagnostics of section 6. Python 3 with NumPy."""
import itertools
from fractions import Fraction as Q
import numpy as np

assert Q(1,25)**2 + Q(24,125)**2 < Q(7,25)**2
D = np.diag([4/5, 3/5])
X, Lx, A, V = np.zeros((4,9,3), dtype=complex)
X[:2,:2] = Lx[2:4,:2] = D
A[:2,:2] = [[0,1/5],[1/5,0]]
A[2:4,:2] = [[0,3/25],[-4/25,0]]
A[4:6,:2] = np.diag(np.sqrt([584,591])/25)
eps = .01
V[-3:] = np.diag([1,1,eps])
Y, Ly, B = np.zeros((3,4,3), dtype=complex)
Y[:2,:2] = Ly[2:,:2] = np.eye(2)
B[0,2] = B[3,0] = 1
Y, Ly, B = (T/np.sqrt(2) for T in (Y,Ly,B))

def gram(T):
    return T.conj().T @ T

def close(x,y):
    assert np.max(np.abs(x-y)) < 2e-12

def f(T,alpha):
    return np.sum(np.linalg.svd(T,compute_uv=False)**(2*alpha))

def unit(T):
    return T/np.linalg.norm(T)

close(gram(A), np.diag([1,1,0]))
for T, S in [(X,Lx),(Y,Ly)]:
    close(gram(T),gram(S))
    close(T.conj().T@S,0)
assert np.linalg.norm(X.conj().T@A) > 0 and np.linalg.norm(Y.conj().T@B)>0
grid = [-.2,-.05,0.,.05,.2]
count = 0
for a,b,c,d in itertools.product(grid, repeat=4):
    z,t = complex(a,b),complex(c,d)
    w,u = 1+abs(z)**2, abs(t)**2
    x = X+z*Lx+t*A
    h = gram(x[:,:2])
    off = (4*t+3*t.conjugate())/25+12*(z.conjugate()*t-z*t.conjugate())/125
    close(h[0,1],off)
    delta = (7/25)**2*u*(w+u)-abs(off)**2
    close(np.linalg.det(h)-(12/25)**2*(w+2*u)**2,delta)
    assert delta >= -1e-14
    if z==0 and t.imag==0:
        close(delta,(7/25)**2*u*u)
    y = Y+z*Ly+t*B
    close(np.linalg.det(2*gram(y)), u*(w*abs(z)**2+u))
    count+=1
print("Grams, quartic cancellation and graph determinant:",count,"complex pairs")

# Strict negative controls are for the compression test, not the full function.
rng = np.random.default_rng(329)
controls = variable = products = 0
for alpha in [.60,.75,.90]:
    q,r = f(X,alpha), f(Y,alpha)
    assert 2>q*(2+eps**2)**alpha
    for t in [.002,.01,.03]:
        y = unit(Y+t*B)
        assert f(y,alpha)>r
        for part in (y[:,:2],y[:2,:]):
            assert f(part,alpha) < r-1e-9
            controls+=1
    for scale in [.001,.01,.02]:
        for _ in range(64):
            z,t,v,s,h = scale*(rng.normal(size=5)+1j*rng.normal(size=5))
            x,y = unit(X+z*Lx+t*A+v*V),unit(Y+s*Ly+h*B)
            assert np.linalg.matrix_rank(x)==np.linalg.matrix_rank(y)==3
            assert f(x[:,:2],alpha)>=q-2e-12 and f(y,alpha)>=r-2e-12
            variable+=1
            # General perturbations, including a copy-dominated regime.
            noise = sum((rng.normal()+1j*rng.normal())*np.kron(unit(C),unit(E))
                        for C in [X,Lx,A,V] for E in [Y,Ly,B])
            for joint in (np.kron(X,Y)+scale*noise,
                          np.kron(x,y)+scale*np.kron(Lx,Ly)+scale**2*noise):
                assert f(unit(joint),alpha)>=q*r-2e-12
                products+=1
print("Failures of one-side tests in the partner (two orientations):",controls)
print("Both ranks increased, first compression passed:",variable)
print("Joint perturbations passing the local inequality:",products)
print("PASS. Finite diagnostics only. The theorem uses the proof, not sampling.")
