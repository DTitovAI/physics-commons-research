"""Exact coefficient identities + two-site diagnostics. No project checker is used."""
import json, math
import numpy as np
import sympy as sp
from scipy.linalg import expm, expm_frechet, norm


def exact_test(m=7):
    # Population dynamics, column convention. B acts first.
    A = sp.Matrix([[-1,0,0],[1,0,0],[0,0,0]])
    B = sp.Matrix([[0,0,0],[0,-1,0],[0,1,0]])
    def mul(P, Q):
        return [sum((P[i]*Q[k-i] for i in range(k+1)), sp.zeros(3)) for k in range(m+1)]
    def es(M):
        return [(M/2)**j / math.factorial(j) for j in range(m+1)]
    U=mul(es(A), es(B))
    Ui=mul(es(-B), es(-A))
    Z=[sp.zeros(3)]+U[1:]
    Q=[sp.zeros(3)]*(m+1)
    X=Z
    for j in range(1,m+1):
        Q=[q+(-1)**(j+1)*x/j for q,x in zip(Q,X)]
        X=mul(X,Z)
    assert Q[2][2,0]==-sp.Rational(1,8) and Q[1][2,0]==0
    assert all(sp.ones(1,3)*q==sp.zeros(1,3) for q in Q)
    def der(P):
        return [(k+1)*P[k+1] for k in range(m)]+[sp.zeros(3)]
    T=der(Q)
    D=[sp.zeros(3)]*(m+1)
    for j in range(m+1):
        D=[d+t/math.factorial(j+1) for d,t in zip(D,T)]
        T=[x-y for x,y in zip(mul(Q,T),mul(T,Q))]
    H=[d-u for d,u in zip(D,mul(der(U),Ui))]
    assert all(x==sp.zeros(3) for x in H[:m])
    return dict(log_degree=m, zero_defect_degrees=list(range(m)),
                forbidden_rate_second_coefficient=str(Q[2][2,0]))


def spin_test():
    I,X,Z=np.eye(2),np.array([[0,1],[1,0]]),np.diag([1,-1])
    kron=np.kron
    I4=np.eye(4)
    def ham(H):
        return -1j*(kron(I4,H)-kron(H.T,I4))
    def dephase(C):
        return kron(C.conj(),C)-np.eye(16)
    A=ham(kron(Z,Z)+.4*kron(X,I))+.2*dephase(kron(Z,I))
    B=ham(.8*kron(I,X))+.7*dephase(kron(I,Z))
    a=A/2
    b=B/2
    # Cubic BCH in closed form, independent of the exact series code above.
    def comm(x,y): return x@y-y@x
    c=comm(a,b)/2
    d=(comm(a,comm(a,b))+comm(b,comm(b,a)))/12
    def U(z): return expm(z*a)@expm(z*b)
    def Q(z): return z*(a+b)+z*z*c+z**3*d
    def obs_err(S):
        o=kron(X,I).reshape(-1,order="F")
        return norm((S.conj().T@o).reshape(4,4,order="F"),2)
    result=[]
    for n in (5,10,20,40):
        h=1/n
        s=.63
        z=s*h
        Un=np.linalg.matrix_power(U(h),n)
        Vn=expm(n*Q(h))
        Us=expm((s-.5)*h*A)@expm(h*b)
        Uz=U(z)
        E,Ep=expm_frechet(Q(z),a+b+2*z*c+3*z*z*d)
        Up=a@Uz+Uz@b
        F=np.linalg.solve(Uz,E)
        Fp=np.linalg.solve(Uz,Ep-Up@F)
        H=Ep@np.linalg.inv(E)-Up@np.linalg.inv(Uz)
        G=Us@np.linalg.inv(Uz)
        R=G@H@np.linalg.inv(G)
        V=Us@F
        P=V@expm(-s*Q(h))
        D=h*(A@V+Us@Fp)
        assert norm(D-h*(A+R)@V)<2e-13
        assert norm(P@expm((n+s)*Q(h))-V@Vn)<2e-12
        assert norm(I4.reshape(-1,order="F")@Q(h))<1e-13
        result.append(dict(period=h, periods=n,
            stroboscopic=obs_err(Un-Vn),
            intermediate=obs_err(Us@Un-P@expm((n+s)*Q(h))),
            correction=norm(R,2)))
    for key in ("stroboscopic","intermediate","correction"):
        ratios=[x[key]/y[key] for x,y in zip(result,result[1:])]
        assert min(ratios)>5, (key,ratios)
    return result


if __name__=="__main__":
    print(json.dumps({"classical_exact":exact_test(), "spin_diagnostic":spin_test()},indent=2))
