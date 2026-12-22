"""Small independent dense checks only. Python 3, NumPy and SciPy."""
import numpy as np
from scipy.linalg import eigvals,svdvals
from scipy.optimize import linear_sum_assignment,brentq
from math import pi,cos,sin,sqrt
def shift(n):
    return np.eye(n,k=-1)
def match(u,v):
    d=abs(u[:,None]-v[None,:])
    a,b=linear_sum_assignment(d)
    assert len(a)==len(u)==len(v)
    return d[a,b].max()
def label(theta):
    r=(2*cos(theta))**(1/3)
    return (r**4-r**(-2))*2**(2/3)/3
def root(n,t):
    q=1/(2*cos(t))
    return sin((n+1)*t)+q*sin((n+2)*t)+(-q)**(n+2)*sin(t)
def angles(n):
    assert n%3==0
    return [brentq(lambda a:root(n,a),pi*j/(n+2),min(pi*(j+1)/(n+2),pi/3),
                   xtol=1e-15) for j in range(1,1+n//3)]
def model(n,m,s):
    X=(shift(n).T+shift(n)@shift(n))*2**(2/3)/3
    T=X@X@X
    F=1j*T-T@T@(np.eye(n)+X/2)/8
    P=np.diag([1]+[0]*(m-1))
    return (np.kron(F,np.eye(m))+np.kron(np.eye(n),shift(m)+shift(m).T)
            +np.kron(s*np.eye(n)+T,P))
def test(n,m,s):
    vals=[]
    count=0
    H=model(n,m,s)
    maxres=0
    for a in angles(n):
        u=label(a)**3
        h=s+u
        A=shift(m)+shift(m).T
        A[0,0]+=h
        ev,V=np.linalg.eigh(A)
        assert abs(ev[-1]-2)>1e-9
        count+=3*int(ev[-1]>2)
        assert (ev[-1]>2)==(h>1+1/m)
        for j in range(3):
            xi=np.exp(2j*pi*j/3)*label(a)
            f=1j*u-u*u*(1+xi/2)/8
            vals.extend(f+ev)
            x=xi*3/2**(2/3)
            v=[0j,0j,1+0j]
            for _ in range(n-1):
                v.append(x*v[-1]-v[-3])
            v=np.array(v[2:])
            z=np.kron(v,V[:,-1])
            e=f+ev[-1]
            left=np.kron(v[::-1],V[:,-1])
            maxres=max(maxres,np.linalg.norm(H@z-e*z)/np.linalg.norm(z),
                        np.linalg.norm(left@H-e*left)/np.linalg.norm(left))
    err=match(np.array(vals),eigvals(H))
    assert err<2e-7 and maxres<1e-9
    print('box',n,m,s,'evanescent',count,'all levels matched',len(vals),
          'error %.3g, max relative profile residual %.3g'%(err,maxres))
def boundary(m):
    A=shift(m)+shift(m).T
    A[0,0]=1+1/m
    v=np.arange(m,0,-1)
    assert np.linalg.norm(A@v-2*v)<2e-13
    # A threshold of 1 would misclassify this control.
    A[0,0]=1+0.5/m
    assert np.linalg.eigvalsh(A)[-1]<2
def dressing(n,m):
    from math import comb
    A=model(n,m,1.28)
    x=np.repeat(np.arange(n),m)
    E=x[:,None]-x[None,:]
    for z in [1j,2.05+0.07j,4-1j]:
        g=(20-z)/(40-z)
        right=A*g**E
        left=A.copy()
        for e in range(-14,15):
            p,v=(40,20) if e>0 else (20,-20)
            for l in range(1,abs(e)+1):
                left+=A*(E==e)*comb(abs(e),l)*(v/(z-p))**l
        assert np.max(abs(left-right))<2e-11
def contour(n,m):
    U,V=shift(n),shift(m)
    A=(5*np.kron(np.eye(n),np.diag([1]+[0]*(m-1)))+
       np.kron(U.T+U@U,np.eye(m))/8+np.kron(np.eye(n),V)/8+
       np.kron(np.eye(n)+U,V.T)/16)
    assert sum(abs(eigvals(A)-5)<1)==n
    # Recover the count using a truncated inverse series without eigenvalues.
    R=np.zeros_like(A,dtype=complex)
    for t in 2*pi*np.arange(32)/32:
        z=np.exp(1j*t)
        B=(5+z)*np.eye(n*m)-A
        Y=np.eye(n*m)-B.conj().T@B/49
        # sum first 2048 terms by doubling
        T=B.conj().T/49
        for k in range(11):
            T=T+Y@T
            Y=Y@Y
        R+=z*T/32
    assert abs(np.trace(R)-n)<2e-5
    return int(np.trace(R).real.round())
if __name__=='__main__':
    for s in (0.55,0.92,1.0,1.21,1.98):test(9,8,s)
    for n in (3,6,12,30,90,300):
        assert len(angles(n))*3==n
    for m in (2,5,17,101):boundary(m)
    dressing(15,3)
    y=[contour(n,m) for n in (3,5) for m in (3,5)]
    assert y==[3,3,5,5]
    print('Threshold controls, angular brackets, rational dressing passed. Coupled contour counts',y)
