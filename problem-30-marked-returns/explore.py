from orbits import *
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
R=np.array([1.,-1.])
def mid(E,j):
 z=fixed(E,[2.6*E,j*np.sqrt(1.1*E)])
 w,v=np.linalg.eig(J(E,z)[1]);u=v[:,w.argmax()]
 u*=np.sign(u[1] if j==1 else u[0])
 d=1e-6
 a=z+d*u
 k=0
 while a[1]*j>0 and k<150:a=P(E,a);k+=1
 l=d*1.1
 for _ in range(10):
    Y,M=J(E,z+u*l,k-1)
    l-=Y[1]/(M@u)[1]
 assert abs(Y[1])<1.e-7
 return Y[0]
def rotate(E,z):
 px=np.sqrt(2*E-z*z+2/3*z**3)
 d=-.5;s=np.sqrt(.75)
 def sec(t,u):return u[0]
 sec.terminal=True;sec.direction=1
 return solve_ivp(lambda t,u:[u[2],u[3],-u[0]*(1+2*u[1]),-u[1]-u[0]**2+u[1]**2],[0,9],[-s*z,d*z,d*px,s*px],atol=3e-14,rtol=3e-14,events=sec).y[[1,3],-1]
def saddles(E):
    out=[]
    for xy in [[-1.4*E,0],[2.6*E,np.sqrt(E*1.13)]]:
        c=fixed(E,xy)
        B=J(E,c)[1]
        w,V=np.linalg.eig(B)
        V=V[:,np.argsort(w)[::-1]]
        out.append((c,V))
    return out,np.log(max(w))
def calc(e,direction=0,K=29):
    sadd,lam=saddles(e);c0,V0=sadd[direction];c1,V1=sadd[1-direction]
    y=rotate(e,mid(e,1-2*direction))
    G=np.array([P(e,R*y,k)*R for k in range(K,0,-1)]+[P(e,y,k) for k in range(K+1)])
    A=J(e,G[:-1])[1]
    U=[V0[:,0]*((G[0]-c0)@V0[:,0])]
    S=[V1[:,1]*((G[-1]-c1)@V1[:,1])]
    for a in A:U.append(a@U[-1])
    for a in A[::-1]:S.append(np.linalg.solve(a,S[-1]))
    U=np.array(U);S=-np.array(S[::-1])
    if U[K]@S[K]<0:S=-S
    W=np.stack((U,S),axis=2)
    b=np.linalg.det(W)[K]
    h=1e-3
    dev=(J(e,G[:-1]+h*U[:-1])[1]-J(e,G[:-1]-h*U[:-1])[1])/(4*h)
    D=np.einsum('ijk,ik->ij',dev,U[:-1])
    Y=np.einsum('ijk,ik->ij',np.linalg.inv(W[1:]),D)
    v=np.sum(abs(Y[K-18:K+18]),axis=0)
    t=np.linalg.norm(G[0]-c0)*np.exp(lam*K)
    x=np.linalg.norm(G[-1]-c1)*np.exp(lam*K)
    print(direction,'lam %.5g det %.4g k %.6g dL %.5g dR %.5g scale %.5g'%(lam,b,v[1],t,x,abs(b)/v[1]))
    return abs(b)/v[1],t,x
if __name__=='__main__':
 for e in map(float,sys.argv[1:]):
    print(e)
    A=calc(e,0); B=calc(e,1)
    T,lam=saddles(e)
    for i,(c,V) in enumerate(T):
        print('saddle',i,'unit estimate',abs(np.linalg.det(V))*[A[1]*B[2],B[1]*A[2]][i]*np.exp(-lam*100)/min(A[0],B[0]))

