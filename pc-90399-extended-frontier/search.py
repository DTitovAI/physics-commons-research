"""Energy search. Run in this folder. Inputs are downloaded only if absent."""
from pathlib import Path
import ctypes as ct, sys, hashlib, json, subprocess
from urllib.request import urlopen
import numpy as np
from scipy.optimize import minimize
from scipy.ndimage import minimum_filter
url='https://raw.githubusercontent.com/JiachenTu/physics-commons-su2-slice-selective/42238be85a8a09bf992f4ee2364ffdc8175ff077/'
def fetch(s):
    p=Path(s)
    if not p.exists():
        p.parent.mkdir(exist_ok=True,parents=True)
        p.write_bytes(urlopen(url+s).read())
    return p.read_bytes()
if not Path('grad.so').exists():
    subprocess.run(['c++','-O3','-std=c++17','-fPIC','-shared','grad.cpp','-o','grad.so'],check=True)
lib=ct.CDLL('./grad.so')
fun=lib.evalq
fun.restype=None
fun.argtypes=[ct.c_int,ct.c_double,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p]
def setup(label,Tnew=None):
    global n,h,T,deg,dt
    desc=json.loads(fetch('frontier/frontier_summary.json'))
    a,=[s for s in desc['points'] if s['file'].startswith(label+'_')]
    b=fetch('frontier/'+a['file'])
    assert hashlib.sha256(b).hexdigest()==a['sha256']
    seed=json.loads(b)
    T=float(Tnew or seed['T'])
    deg=int(seed['target'][2:])
    n=len(seed['ox'])
    h=n//2-1
    dt=T/n
    return np.array(seed['ox'][1:h+1]+seed['oy'][1:h+1],float)
def calc(v,X,der=False):
    v=np.ascontiguousarray(v,dtype=float)
    X=np.ascontiguousarray(X,dtype=float)
    m=len(X)
    assert v.size==2*h and X.shape==(m,2) and n%2==0 and n<=512
    f=np.empty(m)
    g=np.empty((m,2*h)) if der else None
    fun(n,T,deg,v.ctypes.data,m,X.ctypes.data,f.ctypes.data,g.ctypes.data if der else None)
    return (f,g) if der else f
def energy(v):return 2*dt*(v@v)
def waveform(v):
    def sym(a):return [0.]+a.tolist()+a[::-1].tolist()+[0.]
    return dict(target='rx'+str(deg),T=T,ox=sym(v[:h]),oy=sym(v[h:]))
def minima(v,fine=1):
    mins=[]; worst=[]
    for d,e,k,th in [(0,.55,60,.997),(1.30,3.20,200,.995)]:
        xx=np.array(np.meshgrid(np.linspace(d,e,k*fine+1),np.linspace(.85,1.15,20*fine+1))).T.reshape(-1,2)
        y=calc(v,xx).reshape(k*fine+1,-1)
        worst.append(y.min())
        mask=(minimum_filter(y,3)==y)&(y<th+.0018)
        mins.extend(xx[mask.ravel()])
    return np.array(mins),worst
def test(v):
    x=np.array([[0,.88],[.25,1.1],[-.03,.85],[2,.99],[-3.2,1.15]])
    f,g=calc(v,x,True)
    dif=np.array([(calc(v+t,x)-calc(v-t,x))/2.e-6 for t in 1.e-6*np.eye(len(v))])
    err=np.max(abs(dif.T-g))
    print('gradient max error',err,flush=True)
    assert err<1.e-7
def refined_minima(v):
    x,w=minima(v,1)
    z=[]
    for u,l in x:
        ab=(0,.55) if u<1 else (1.3,3.2)
        obj=lambda c:calc(v,c.reshape(1,2))[0]
        r=minimize(obj,np.array([u,l]),method='L-BFGS-B',bounds=[ab,(.85,1.15)],
                   options=dict(ftol=1.e-13,gtol=1.e-8))
        z.append(r.x)
    z=np.array(z)
    vals=calc(v,z)
    return z,[vals[z[:,0]<1].min(),vals[z[:,0]>1].min()]
def solve(v,path,rounds=10,refinement=None):
    if not refinement:test(v)
    grid=np.array([(u,l)for u in np.r_[np.linspace(0,.55,13),np.linspace(1.30,3.2,39)]for l in [.85,.925,1.,1.075,1.15]])
    guard,buffer,cap,iters=refinement or (.00015,.000085,.9998,55)
    for i in range(rounds):
        more,w=refined_minima(v) if refinement else minima(v,1 if i<4 else 2)
        print('round',i,'E',round(energy(v),8),'minima',w,'peak',np.hypot(v[:h],v[h:]).max(),flush=True)
        if i and min(w[0]-.997,w[1]-.995)>buffer and np.hypot(v[:h],v[h:]).max()<1:
            Path(path).write_text(json.dumps(waveform(v))+'\n')
            if i>=3:break
        grid=np.unique(np.vstack([grid,more]),axis=0)
        goal=np.where(grid[:,0]<1,.997,.995)+guard
        cache={}
        def cons(x):
            if not cache or not np.array_equal(x,cache['v']):
                u,y=x[:h],x[h:]
                f,g=calc(x,grid,True)
                cache.update(v=x.copy(),c=np.r_[100*(f-goal),cap**2-u*u-y*y],
                             J=np.vstack([100*g,-2*np.hstack([np.diag(u),np.diag(y)])]))
            return cache
        res=minimize(energy,v,method='SLSQP',jac=lambda x:4*dt*x,
                     constraints=dict(type='ineq',fun=lambda x:cons(x)['c'],jac=lambda x:cons(x)['J']),
                     options=dict(ftol=1.e-8,maxiter=iters))
        print('SQP',len(grid),res.nit,res.message,flush=True)
        v=res.x
    return v
def refine(label):
    global T,n,h,dt,deg
    seed,n,T,guard,buffer,cap={
        'rx180_T42N512':('rx180_T42',512,42.,.0000045,.0000029,.99998),
        'rx90_T29.375':('rx90_T30',292,29.375,.000011,.000006,.9998),
        'rx180_T33.25':('rx180_T40',352,33.25,.000027,.000020,.9998)
    }[label]
    p=json.loads(Path(seed+'_opt.json').read_text())
    h=n//2-1
    deg=int(p['target'][2:])
    dt=T/n
    def interp(u):
        return np.interp((np.arange(h)+1.5)/n,(np.arange(len(u))+.5)/len(u),u)
    v=np.r_[interp(p['ox']),interp(p['oy'])]
    return solve(v,label+'_opt.json',refinement=(guard,buffer,cap,70))
if __name__=='__main__':
    if sys.argv[1]=='refine':
        refine(sys.argv[2])
    else:
        v=setup(sys.argv[1])
        solve(v,sys.argv[1]+'_opt.json')
