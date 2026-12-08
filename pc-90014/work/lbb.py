from flowb import *
import os
st=time.monotonic()
def report(*a):print(round(time.monotonic()-st,2),*a,flush=True)
def run(x,f,n,name,mem,scale):
    J,g=f.fg(x)
    base=J
    J,g=J/base,g/base
    pairs=[];skip=0
    report('it',0,'M',np.sqrt(base),'grad',np.linalg.norm(g))
    start=x.copy()
    for j in range(1,n+1):
        d=g.copy();A=[]
        for s,y,r in reversed(pairs):
            a=r*(s@d);d-=a*y;A.append(a)
        d*=scale
        for (s,y,r),a in zip(pairs,reversed(A)):
            d+=s*(a-r*(y@d))
        d=-d
        v=d@g
        assert v<0
        h=1.
        for trial in range(10):
            yx=x+h*d
            F,G=f.fg(yx)
            F,G=F/base,G/base
            if F<=J+h*v*0.0001:break
            if not np.isfinite(F):h*=.15
            else:h*=max(.05,min(.6,-.5*h*v/(F-J-h*v)))
        else:
            report('line search stalled');break
        s=yx-x;y=G-g;den=s@y
        if den>1.e-20:
            pairs.append((s.copy(),y.copy(),1./den))
            if len(pairs)>mem:pairs.pop(0)
            scale=den/(y@y)
        J,x,g=F,yx,G
        report('it',j,'M',round(np.sqrt(J*base),12),'grad',round(np.linalg.norm(g),7),'step',round(h,5),'scale',round(scale,8),'dx',round(np.linalg.norm(x-start),5))
        np.save(name+'.part.npy',x)
        os.replace(name+'.part.npy',name+'.npy')
        if j%20==0:np.save(name+'-%04d.npy'%j,x)
        if P(name+'.stop').exists():break
    save_json(name+'.json',x)
if __name__=='__main__':
 _,name,init,n,lg,K,steps,order,mem,scale=sys.argv
 x=start().ravel() if init=='initial' else np.load(init).ravel()
 run(x,Flow(int(lg),int(K),int(steps),int(order)),int(n),name,int(mem),float(scale))
