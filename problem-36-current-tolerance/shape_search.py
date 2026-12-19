from coils import *
# Floating point exception flags from BLAS are noisy on some Apple systems.
# Check returned arrays explicitly for finite values.
np.seterr(all='ignore')
def qp(H,b,g,D,pen):
    R=cho_factor(H)
    v=cho_solve(R,-b)
    y=g+D@v
    if y.min()>=0:return v
    W=cho_solve(R,D.T)
    q=D@W
    q.flat[::len(q)+1]+=1/pen
    # minimize .5 z^T q z + y^T z over z>=0.
    z=np.zeros_like(y)
    free=np.zeros(len(q),bool)
    for _ in range(3*len(q)):
        w=y+q@z
        w[free]=0
        if w.min()>=-1.e-10:break
        free[w.argmin()]=True
        while np.any(free):
            u=np.zeros_like(z)
            u[free]=np.linalg.solve(q[np.ix_(free,free)],-y[free])
            if u.min()>=0:
                z=u
                break
            a=np.where(u<0,z/(z-u),np.inf)
            z+=min(a)*(u-z)
            k=a.argmin()
            free[k]=False
            z[k]=0
    return v+W@z
def solve(z,out,r,u,v,nc,N,tight,it,mu,pen,speed,reg,report=10):
    z=resize(z,r)
    freq=(np.arange(2*r+1)+1)//2
    F0=np.tile(np.repeat(freq,3),4)
    penalty=np.r_[reg*F0**4,[0.]*3]
    diagonal=np.r_[1+(F0/3)**4,[.1]*3]
    start=time.time()
    def merit(z,f,G,s):
        a=pen*norm(np.minimum(G,0))**2
        return f@f+speed*(s@s)+z@(penalty*z)+a
    for itno in range(it+1):
        f,J=field(z,u,v,nc)
        g,D,s,M,h=geom(z,N,tight)
        assert all(np.isfinite(a).all() for a in (J,f,z,D,h,g))
        H=J.T@J+speed*(M.T@M)
        b=J.T@f+speed*(M.T@s)+penalty*z
        H.flat[::len(H)+1]+=penalty
        curr=merit(z,f,g,s)
        if itno%report==0 or itno==it:
            print(r,itno,'%.4g %.4g mu=%.2g worst=%.4g'%(f@f,curr,mu,g.min()),' '.join('%.5g'%x for x in h),'%.1f'%(time.time()-start),flush=True)
            save(z,out)
        if itno==it: break
        for j in range(14):
            step=qp(H+np.diag(mu*diagonal),b,g,D,pen)
            lossnew=step@H@step+2*(b@step)+pen*(norm(np.minimum(g+D@step,0))**2-norm(np.minimum(g,0))**2)
            zz=z+step
            if norm(step)>1.3: mu*=5;continue
            G,_,sp,_,_=geom(zz,N,tight)
            val=merit(zz,field(zz,u,v,nc,False),G,sp)
            ratio=(val-curr)/min(lossnew,-1.e-30)
            if val<curr:
                z=zz
                if ratio>.7:mu=max(mu*.4,1.e-13)
                if ratio<.2:mu*=1.8
                break
            else:mu*=4
        else:break
    save(z,out)
    return z
if __name__=='__main__':
    name=sys.argv[1]
    z=load(sys.argv[2]) if len(sys.argv)>2 else circle()
    for stage in [(3,12,24,64,72,1.,45,.06,.08,1.e-4,5.e-8),
                  (5,14,26,80,96,.7,65,.001,.008,1.e-6,1.e-10),
                  (8,16,32,96,112,.25,90,.00004,.001,1.e-7,5.e-13),
                  (12,20,40,112,144,.10,100,.00001,.0006,5.e-9,1.e-14),
                  (16,24,48,144,200,.00,110,1.e-6,.0004,1.e-9,5.e-16)]:
        z=solve(z,name+'.json',*stage)
        save(z,name+'-%d.json'%stage[0])

