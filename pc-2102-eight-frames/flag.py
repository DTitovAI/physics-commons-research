"""Check the explicit qutrit lift and the sign of its noise obstruction."""
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    from matrices import np, rho, out, F, frames, P, I, mat, filt, x, y, z, p, dag
V=np.kron(I,np.eye(3,2))
Z=np.kron(I,np.diag([0,0,1]))
effects=[Z]
for prob,U in [(p,mat([-1.5,x,y])),(1-p,mat([4,-.6,z]))]:
    for H in [I,*P]:
        U1=U@H
        effects.append(np.sqrt(prob/4)*V@F@np.kron(U1,U1.conj())@dag(V))
assert np.linalg.norm(sum(dag(a)@a for a in effects)-np.eye(6))<1.e-11
for e in [.001,.5,.999]:
    def lift(Q):
        return (1-e)*V@Q@dag(V)+e*Z/2
    a,b=lift(rho),lift(out)
    assert np.linalg.eigvalsh(a).min()>0 and np.linalg.eigvalsh(b).min()>0
    assert np.linalg.norm(sum(K@a@dag(K) for K in effects)-b)<1.e-11
    assert np.linalg.norm(dag(V)@b@V-(1-e)*out)<1.e-11
print('Full-rank flag conversion at 0.001, 0.5, 0.999, residuals < 1e-11.')
from fractions import Fraction as Q
for b in [Q(1,1000000),Q(1,2),Q(1)]:
    assert (1+Q(2,5)*(1-b))/2 < Q(7,10)
print('Separable leakage strictly reduces the allowed overlap.')
