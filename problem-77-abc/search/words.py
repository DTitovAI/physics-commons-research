from field import *
from itertools import product
from functools import lru_cache
def pos(c,h):
    return np.array([tau/4+c*h[0],-c*h[0],tau/8+c*h[1]])
def shift(i,j):return np.array([1+(i-j)//2,1-(i-j)//2,(i+j)//2])
G=np.array([[1.,-1,0],[0,0,1]]).T
def seed(a,b,c):
    e=a*b;f=c*b
    x={(1,1):1.73796256676042,(-1,-1):1.724044494703074,(-1,1):tau/2-1.4118145,(1,-1):tau/2-1.4118145}[e,f]
    return [x-tau/4,.002455*(e-f)*.5,15.83 if f==1 else 16.13]
@lru_cache(None)
def shoot(w):
    n=len(w)
    z=np.array([seed(w[i-1],s,w[(i+1)%n]) for i,s in enumerate(w)])
    for it in range(14):
        A=np.zeros((3*n,3*n));b=np.empty(3*n); data=[]
        for i,s in enumerate(w):
            j=(i+1)%n
            t=w[j]; x=pos(s,z[i]); xx=pos(t,z[j]); d=shift(s,t)
            if abs(z[i,2]-16)>1.5:raise ValueError((w,it,i,z[i]))
            for correction in range(8):
                y=phi(x,z[i,2])
                err=(y[0]+y[1]-tau*.25-2*tau)
                if abs(err)<1.e-11:break
                z[i,2]-=np.clip(err/(vel(y)[0]+vel(y)[1]),-.5,.5)
            y,M=phi(x,z[i,2],True)
            E=M@(s*G)
            h=slice(i*3,i*3+3);b[h]=y-xx-d*tau
            A[h,i*3:i*3+2]=E;A[h,3*i+2]=vel(y);A[h,3*j:3*j+2]-=t*G
            W=project(y,np.array([1,1,0]))
            data.append(np.array((W@E)[[0,2],:])*t)
        if np.max(abs(b))<2e-11: return z,np.array(data)
        dz=np.linalg.solve(A,-b)
        z[:,:2]+=dz.reshape(n,3)[:,:2]
    raise ValueError((w,it,np.max(abs(b))))
def vec(w):
    z,J=shoot(w)
    A=np.eye(2)
    for a in J:A=a@A
    ev,E=np.linalg.eig(A)
    assert np.max(abs(ev))>1.1
    return z[0],(E[1]/E[0])[np.argsort(-abs(ev))],J[0]
def label(w):return ''.join('+' if i==1 else '-' for i in w)
def cyclic(w,m):return w[m:]+w[:m]
def ww(k):return list(product([-1,1],repeat=k))
def descriptions(k):
    R={}
    for word in ww(k):
        w=cyclic(word,(k-1)//2)
        z,e,j=vec(w)
        R[word]=z,e,j
    return R
if __name__=='__main__':
    for k in (3,5):
        R=descriptions(k);lo=1e10;hi=0;my=0;mv=0
        for w,(z,e,j) in R.items():
            L=np.array([[1.,1],list(e)])
            t=[]
            for v in (-1,1):
                r=w[1:]+(v,)
                z1,e1,j1=R[r]
                L1=np.array([[1.,1],list(e1)])
                b=np.linalg.solve(L1,z1[:2]-R[cyclic(w,1)][0][:2])
                m=np.linalg.solve(L1,j@L);t.extend((b[0]*1.e6,b[1]*1.e6,m[0,0]))
                lo=min(lo,abs(m[0,0]));hi=max(hi,abs(m[0,0]));my=max(my,abs(b[0]));mv=max(mv,abs(b[1]))
            if w[0]==1:print(label(w),z.round(6),e.round(5),np.round(t,3))
        print(k,lo,hi,my,mv)
