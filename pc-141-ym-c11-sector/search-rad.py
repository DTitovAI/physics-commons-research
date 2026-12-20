import numpy as np
def grid(n):
 r=(np.arange(n)+.5)[:,None]*np.pi/n
 s=r/3*((np.arange(n)+.5)/n)
 X=2*np.cos(r)*np.cos(s)+np.cos(2*s)
 J=np.sin(r)**2*(np.cos(3*s)-np.cos(r))**2*r
 return X, J, 2*r*r+6*s*s
if __name__=='__main__':
 X,J,R=grid(360)
 for c in [.97,.87,.84,.80,.78,.75,.74,.72,.70,.68,.65,.60,.50,0]:
    p=J*np.exp(2*X-c*R)
    print(c,(p*X).sum()/p.sum()/3)
