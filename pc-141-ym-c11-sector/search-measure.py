import numpy as np
n=100
z=np.exp(1j*np.linspace(0,2*np.pi,n,endpoint=False))
a,b=np.meshgrid(z,z)
U=np.stack([a,b,np.conj(a*b)],2).reshape(-1,3)
Z=U.sum(1)
M=6-2*(U*np.conj(Z[:,None])).real
X=Z.real;Y=Z.imag
Y2=Y*Y
haar=abs((U[:,0]-U[:,1])*(U[:,2]-U[:,1])*(U[:,0]-U[:,2]))**2
for tau in (2,3,4,4.1):
 w=haar*np.exp(tau*X);w=w/w.sum()
 u=w@X/3
 ea=w@(X**2+Y2-1)
 g=8*u/tau
 t=w@(M.sum(1));xm=M.max(1)
 print(tau,u,ea,g,t,'naive',t-8*(3-3*u),'ind',t*u,'min',t-np.sqrt(w@xm**2*(w@(3-X)**2)), 'corr',1.5*ea-3*ea/tau,'residual',.625*t*u-1.5*ea+3*ea/tau)
 B=1-U.real
 print('Cauchy',t-np.sqrt(w@(M**2).sum(1)*(w@(B**2).sum(1))),'adj err',w@(M**2).sum(1),w@(B**2).sum(1))
