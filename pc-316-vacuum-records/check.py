"""Deterministic finite tests. Run with Python 3 and NumPy."""
from fractions import Fraction as Fr
from math import sqrt, log, log1p
import numpy as np

def near(x, y, tol=2e-12):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)

def ket(z):
    return np.array([sqrt(1-z),0,0,sqrt(z)], dtype=complex)

def pure(x):
    return np.outer(x, x.conj())

def ext(r):
    return r.reshape(2,2,2,2).trace(axis1=1,axis2=3)

def measure(r, P):
    Q = np.eye(len(r))-P
    return P@r@P+Q@r@Q

def d(t,p):
    return t*(log(t)-log(p))+(1-t)*(log1p(-t)-log1p(-p))

def b(x):
    return (1-sqrt(max(0,1-x)))/2

def run():
    P = np.diag([1,0,1,0])
    O = pure(ket(.5))
    S = pure(np.array([1,0,0,-1])/sqrt(2))
    e0, e1 = np.diag([1.,0,0,0]), np.diag([0.,0,0,1])
    near((O+S)/2, (e0+e1)/2)
    def selective(r):
        w = np.trace(r@O).real
        return w*r+(1-w)*measure(r,P)
    for r in [O,S,e0,e1]:
        near(ext(selective(r)),ext(r))
        near(ext(measure(r,P)),ext(r))
    near(selective(O),O)
    near(((selective(O)+selective(S)-selective(e0)-selective(e1))/2)[0,3],.25)
    near(measure(O,O),O)
    near(ext(measure(e0,O)),np.eye(2)/2)
    near(1-np.trace(O@measure(O,P)),.5)
    print("Three omitted-test examples: coherence difference 1/4, changed exterior I/2, vacuum leakage 1/2")

    Z = 2*P-np.eye(4)
    for n in range(1,51):
        p = Fr(n,100)
        q = 4*p*(1-p)
        assert 1-q == (1-2*p)**2 and 1-2*p >= 0
        y = ket(float(p))
        near(1-abs(np.vdot(y,Z@y))**2,float(q))
        near(b(float(q)),float(p))
        near(1-np.trace(pure(y)@measure(pure(y),P)),float(q)/2)
    print("Phase flip equality and stochastic readout checked at 50 probabilities")

    count = 0
    for i in range(1,50):
        p = i/100
        for j in range(i+1,51):
            t = j/100
            S0 = d(t,p)
            lo, hi = 0., t
            for _ in range(70):
                x = (lo+hi)/2
                if d(t,x) > S0:
                    lo = x
                else:
                    hi = x
            near(4*hi*(1-hi),4*p*(1-p))
            for a,c in [(.02,.95),(.7,.12),(.1,.8),(0.,1.)]:
                assert d((1-t)*a+t*c,(1-p)*a+p*c) <= S0+1e-12
            count += 1
    print("Binary divergence and inverted leakage bound at equality:",count,"ordered pairs")
    # Independently evaluate the two diagonal Kraus operators of (8).
    from math import asin,cos,sin,pi
    count = 0
    for C in [1,1.001,1.5,2,5,100,10000]:
        s=1/C
        weights=np.array([s/2,s/2]+([] if C==1 else [(1-s)/2]*2))
        n=len(weights)
        omega=np.diag(np.sqrt(weights)).ravel()
        left,right=np.eye(n*n)[[0,n+1]]
        mix=pure((left+1j*right)/sqrt(2))
        near(max(np.array([.5,.5]+[0.]*(n-2))/weights),C)
        for k in range(101):
            delta=k/100
            a=asin(delta)/2
            ang=np.array([pi/4-a,pi/4+a]+[pi/4]*(n-2))
            ops=[np.kron(np.eye(n),np.diag(g(ang))) for g in (np.cos,np.sin)]
            near(sum(M.T@M for M in ops),np.eye(n*n))
            near(np.linalg.norm(ops[1]@right)**2-np.linalg.norm(ops[1]@left)**2,delta)
            q=1-sum(abs(np.vdot(omega,M@omega))**2 for M in ops)
            v=(1-cos(a))/(2*C)
            near(q,4*v*(1-v))
            if k==100:
                near(ops[0]@mix@ops[0].T,pure(left)/2)
                near(ops[1]@mix@ops[1].T,pure(right)/2)
            count+=1
    print("Record gap and optimal leakage at equality:",count,"instruments, including perfect readouts")
    print("All finite tests passed")

if __name__=="__main__":
    run()
