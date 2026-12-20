import cvxpy as cp,numpy as np
def envelope(d=4,n=40):
 a,b=np.meshgrid(np.cos(np.arange(0,n+1)*np.pi/(2*n)),np.cos(np.arange(n+1)*np.pi/n))
 a=a.ravel();b=b.ravel()
 X=2*a*b+2*a*a-1;Y=2*(b-a)*np.sqrt(1-a*a)
 x=X/3;y=Y/3
 G=(1.5+X-X*X/2+Y*Y/6)/9
 H=(1.5-X+X*X/6-Y*Y/2)/9
 J=(-Y-2*X*Y/3)/9
 V=np.stack([G,J,J,H],1).reshape((-1,2,2));l,w=np.linalg.eigh(V)
 assert l.min()>-1e-9
 C=(w*np.sqrt(np.maximum(0,l))[:,None,:]).transpose(0,2,1)
 B=[(i,j) for j in range(0,d+1,2) for i in range(d+1-j) if i+j]
 def z(i,j):return x**max(0,i)*y**max(0,j)
 D=[];L=[]
 for i,j in B:
  D.append(np.einsum('ijk,ik->ij',C,np.stack([i*z(i-1,j),j*z(i,j-1)],1)))
  L.append(G*i*(i-1)*z(i-2,j)+H*j*(j-1)*z(i,j-2)+2*J*i*j*z(i-1,j-1)-8/3*(i+j)*z(i,j))
 D=np.array(D); L=np.array(L)
 m=cp.Variable(len(B));u=cp.Variable();c=cp.Variable(nonneg=True)
 q=cp.Variable(); p=u+q*(x-0.432)-x*x+L.T@m-3*c*X
 prob=cp.Problem(cp.Minimize(u),[cp.SOC(c+p,cp.vstack([2*D[:,:,0].T@m,2*D[:,:,1].T@m,c-p]))])
 prob.solve(solver='CLARABEL')
 print(d,prob.status, q.value,u.value, c.value,dict(zip(B,m.value.tolist())),flush=True)
for d in range(1,5):envelope(d,30)

