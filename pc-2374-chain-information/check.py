"""Independent finite examples and falsification controls. See proof.md for the theorems."""
from fractions import Fraction as Q
from math import log2, isclose
import numpy as np


def close(a,b):
    assert isclose(a,b,rel_tol=1e-9,abs_tol=1e-10), (a,b)


def H(p):
    return -sum(float(x)*log2(float(x)) for x in p if x>0)


def entropy(s):
    assert np.linalg.norm(s-s.conj().T)<1e-10
    lam = np.linalg.eigvalsh(s)
    assert min(lam)>-1e-11
    close(sum(lam),1)
    return H(lam)


def ptrace(s, dims, j):
    out = np.trace(s.reshape((*dims,*dims)),axis1=j,axis2=j+len(dims))
    return out.reshape(s.shape[0]//dims[j],-1)


def mi(s,a,b):
    return entropy(ptrace(s,(a,b),0))+entropy(ptrace(s,(a,b),1))-entropy(s)


def flag_test():
    # Entangled, noncommuting and product branches, with a nonuniform flag.
    b = np.array([1,0,0,1])/np.sqrt(2)
    c = np.array([1,2j,-1,0])/np.sqrt(6)
    states = [np.outer(b,b), np.outer(c,c.conj()), np.diag([0,1.,0,0])]
    probs = [1/7,2/7,4/7]
    full = sum(p*np.kron(np.diag(np.eye(3)[i]),s)
               for i,(p,s) in enumerate(zip(probs,states)))
    avg = ptrace(full,(3,2,2),0)
    xa = ptrace(full,(3,2,2),2)
    xb = ptrace(full,(3,2,2),1)
    given = sum(p*mi(s,2,2) for p,s in zip(probs,states))
    close(given, mi(full,6,2)-mi(xb,3,2))
    close(mi(avg,2,2)-given,mi(xa,3,2)+mi(xb,3,2)-mi(full,3,4))
    assert abs(mi(avg,2,2)-given-mi(xa,3,2)-mi(xb,3,2)) > .1
    # A uniform slot construction on classical distributions.
    for n in range(2,18):
        rho = np.diag([.42,.07,.11,.40])
        pad = np.diag([.3,.2,.3,.2])
        states = [rho]+[pad]*(n-1)
        s = sum(np.kron(np.diag(np.eye(n)[i]),q) for i,q in enumerate(states))/n
        sb = ptrace(s,(n,2,2),1)
        close(n*(mi(s,2*n,2)-mi(sb,n,2)),mi(rho,2,2))
    print("Flag, mixture and missing-joint-term controls passed.")


def interval_test():
    # Local depolarization leaves the classical register untouched.
    for k in range(1,16):
        r=k/16
        p=(1-r)/2
        enc=np.diag([(1-p)/2,p/2,p/2,(1-p)/2])
        close(mi(enc,2,2),1-H([p,1-p]))
        assert 0 < mi(enc,2,2) < 1
        def dep(s):
            return r*s+(1-r)*np.trace(s)*np.eye(2)/2
        basis = np.array([[1,1j], [1j,1]])/np.sqrt(2)
        for s in [np.diag([1,0]),np.array([[.5,.3j],[-.3j,.5]])]:
            assert np.linalg.norm(dep(basis @ s @ basis.conj().T)-
                                  basis @ dep(s) @ basis.conj().T)<1e-12
        bell=np.array([1,0,0,1])/np.sqrt(2)
        t=np.outer(bell,bell)
        # Noisy effect on the first wire in the presence of a spectator.
        effect=dep(np.diag([1,0]))
        lhs=dep(ptrace(np.kron(effect,np.eye(2)) @ t,(2,2),0))
        rhs=(r*r*t+(1-r*r)*np.eye(4)/4)[:2,:2]
        assert np.linalg.norm(lhs-rhs)<1e-12
    print("Restricted channels with spectator passed. Interval at r=1/2 is [%.9f, 1]."%
          (1-H([.25,.75])))


def exact():
    vertices=[(Q(0),Q(0)), (Q(1),Q(0)), (Q(0),Q(1)), (Q(1),Q(1))]
    assert tuple((a+b)/2 for a,b in zip(vertices[0],vertices[3])) == \
           tuple((a+b)/2 for a,b in zip(vertices[1],vertices[2]))
    # Eliminate t = I(XY:B), z = I(XB:Y), r = I(PB:X).
    # Last entry is the constant. The four rows are >= 0.
    rows=[(1,-1,0,-1),(0,1,0,-1),(-1,0,1,0),(0,0,-1,1)]
    assert tuple(map(sum,zip(*rows)))==(0,0,0,-1)
    # Adjacent facets x=0 and y=0 of the quadrilateral with vertices
    # (0,0),(1,1/4),(3/4,3/4),(1/4,1), each with a unique opposite maximum.
    for k in range(1,25):
        x,y=Q(1,100*k),Q(1,80*k)
        assert 0 < (y-x/4)/(1-x) < 1
        assert 0 < (x-y/4)/(1-y) < 1
        assert Q(1,4)/x != Q(1,4)/y
    # On the triangle the same two cross slacks vanish.
    assert Q(0)/x==Q(0)/y
    print("Exact square cancellation and overlapping-pyramid obstruction passed.")


if __name__ == "__main__":
    exact()
    flag_test()
    interval_test()
