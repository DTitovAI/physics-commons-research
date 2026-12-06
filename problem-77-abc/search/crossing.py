from field import *
import sys
def shoot(a,t,m,k):
    def f(z):
        a,t=z
        if not .1< t < 120:return np.ones(2)*100,np.eye(2)
        p,M=phi(fixedLine(a),t,True)
        x,y,w=p
        J=np.column_stack([M[:,0]-M[:,1],vel(p)])
        return np.array([x+y-tau/4-m*tau,w-tau/8-k*tau/2]),np.vstack((J[0]+J[1],J[2]))
    R=root(f,[a,t],jac=True,tol=2e-13)
    if np.linalg.norm(R.fun)>5e-8:return
    A,T=R.x
    return A,T
def scan(a0,lo,hi,nn,cap,sign):
    from scipy.ndimage import minimum_filter
    dt=.12
    grid=a0+sign*np.geomspace(lo,hi,nn)
    T=np.arange(int(cap/dt)+1)*dt
    Q=np.array([trace(fixedLine(a),len(T)-1,dt) for a in grid])
    X=(Q[:,:,0]+Q[:,:,1]-tau/4)/tau;Z=(Q[:,:,2]-tau/8)*2/tau
    r=np.hypot(X-X.round(),(Z-Z.round())*.5)
    starts=np.column_stack(np.where((r==minimum_filter(r,(4,5)))&(r<.022)))
    results=[]
    for i,j in starts:
        if j<10:continue
        m,k=round(X[i,j]),round(Z[i,j])
        if m==k: continue
        ret=shoot(grid[i],T[j],m,k)
        if ret is None:continue
        a,t=ret
        if not lo*.94<sign*(a-a0)<hi*1.03 or t>cap:continue
        if any(abs(aa-a)<1e-11 and abs(tt-t)<1.e-7 for aa,tt in results):continue
        results.append((a,t))
        x=fixedLine(a)
        y,M=phi(x,t,True)
        R=np.array([[0,-1,0],[-1,0,0],[0,0,-1]])
        B=R@np.linalg.solve(M,R@M)
        D=np.array([1.,1.,0]);U=np.array([[1,-1,0],[0,0,1]]).T
        L,E=np.linalg.eig(np.linalg.pinv(U)@project(x,D)@B@U)
        h=np.argmax(abs(L))
        if abs(L[h])<1.5:continue
        pred=E[1,h]/E[0,h]
        print('%.16g %.16g %d %d %.4g %.6g %.3g %.2g'%(a,2*t,m,k,L[h],pred,a-a0,np.linalg.norm(vel(y))),flush=True)
if __name__=='__main__':
    sign=int(sys.argv[1]);aa=[1.73796256676042,4.68535089171937][int(sys.argv[2])]
    scan(aa,float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),float(sys.argv[6]),sign)
