"""Finite tests of the exact phase separator, including the folded spectrum."""
import numpy as np
from math import pi,floor,sin,acos,cos,sqrt

def plan(x):
    m=floor(pi/x)
    if abs(m*x-pi)<1e-13:
        return np.array([0,m]),np.array([.5,.5])
    w=np.array([sin(x),-sin((m+1)*x),sin(m*x)])
    assert min(w)>=0
    return np.array([0,m,m+1]),w/sum(w)

for a,b in [(1.,-1.),(.5,-.5),(.8,.799),(.5,.5-1.e-6),(.9999,1.),(-.7,.6),(-1.,0.)]:
    sets=[np.unique([acos(q),-acos(q)]) for q in (a,b)]
    plans=[plan(acos(max(-1.,min(1.,cos(x-y))))) for x in sets[0] for y in sets[1]]
    def mark(t):
        w=np.ones(1)
        for idx,p in plans:
            w=np.kron(w,np.sqrt(p)*np.exp(1j*idx*t))
        return w
    A,B=(np.column_stack([mark(t) for t in s]) for s in sets)
    overlap=np.linalg.norm(A.conj().T@B)
    # Poor conditioning in computing very small angular distances by acos(cos)
    # is avoided below by reducing the angle directly.
    if overlap>1.e-9:
        from math import remainder
        plans=[plan(abs(remainder(x-y,2*pi))) for x in sets[0] for y in sets[1]]
        A,B=(np.column_stack([mark(t) for t in s]) for s in sets)
    assert np.linalg.norm(A.conj().T@B)<1.e-8
    op=np.eye(A.shape[0])-2*A@np.linalg.pinv(A)
    assert np.linalg.norm(op@B-B)<1.e-7 and np.linalg.norm(op@A+A)<1.e-7
    assert max(max(idx) for idx,p in plans)<=1+pi/abs(a-b)+1.e-9
    print(a,b,"both phase signs, orthogonality and inverse-gap bound OK")
# One pair alone need not work on the opposite phase.
idx,p=plan(1.3-.4)
assert abs(sum(p*np.exp(1j*(1.3+.4)*idx)))>0.1
print("single-sign shortcut rejected")
