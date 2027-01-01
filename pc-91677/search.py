"""Optional floating-point search at c=1. The certificate uses only the saved integers."""
import numpy as np, json
m=500
x=np.arange(6*m)[:,None]/m+.5/m
y=np.arange(0,121,dtype=float)[None,:]/20
K=np.clip((1-(x-y)**2)/(4*x*np.maximum(y,1.e-16)),0,1)
p=np.ones(y.shape[1])/y.shape[1]
w=(np.sqrt(2/np.pi)*x**2*np.exp(-x*x/2)/m).ravel()
for t in range(4500):
 u=np.sqrt(K@p)
 d=K.T@(w/u)
 p*=d/(w@u)
 p/=p.sum()
 if t in (0,100,500,4499):print(t,(w@u)**2,max(d)*(w@u))
z=np.maximum(1,np.rint(p*10**13).astype(np.int64))
print(json.dumps(z.tolist()))
