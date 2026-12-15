"""Independent periodic foam construction. Generate the initial geometry from symmetry.
Run in a scratch directory. Requires NumPy and SciPy. No input files.
"""
import numpy as np
from itertools import product
from scipy.spatial import Voronoi
from scipy.optimize import minimize

# Unit cell volume one. Start with the two cubic sublattices separated by
# half the space diagonal. At the three cyclic edge midlines of the box
# [0,1]^3, complete an axial chain by translating by one along that line.
sites=np.array([[0,0,0],[1,1,1]]+
    [np.roll([u,0.,1.],j).tolist() for j in range(3) for u in (.5,1.5)])

class Grid:
    def __init__(self):
        self.p=[]
        self.key={}
        self.t=[]
    def corner(self,v):
        key=tuple(np.rint(v*10**10).astype(np.int64)%(2*10**10))
        if key not in self.key:
            self.key[key]=len(self.p)
            self.p.append(v-2*np.floor((v+1e-8)/2))
        i=self.key[key]
        s=np.rint((v-self.p[i])/2).astype(int)
        assert np.max(np.abs(v-self.p[i]-2*s))<1e-8
        return [i,*s]
    def triangle(self,i,j,h,u,v,w):
        self.t.append([i,j,*h,*self.corner(u),*self.corner(v),*self.corner(w)])
    def output(self):return np.array(self.p),np.array(self.t,dtype=int)

def start():
    shifts=[(0,0,0)]+[h for h in product((-1,0,1),repeat=3) if any(h)]
    cloud=np.vstack([sites+2*np.array(h) for h in shifts])
    v=Voronoi(cloud)
    g=Grid()
    counts=np.zeros(8,dtype=int)
    for (i,j),vertices in zip(v.ridge_points,v.ridge_vertices):
        if j<i:i,j=j,i
        if i>=8 or i>j%8:continue
        assert i!=j%8 and -1 not in vertices
        h=shifts[j//8]
        z=v.vertices[vertices]
        o=z.mean(axis=0)
        for a,b in zip(z,np.roll(z,-1,axis=0)):
            if np.cross(a-o,b-o)@(cloud[j]-cloud[i])<0:a,b=b,a
            g.triangle(i,j%8,h,o,a,b)
        counts[i]+=1
        counts[j%8]+=1
    assert list(counts)==[12,12]+[14]*6
    return g.output()

def unpack(p,t):
    c=t[:,5:].reshape((-1,3,4))
    ix=c[:,:,0]
    return ix,p[ix]+2*c[:,:,1:]
def refine(p,t):
    g=Grid()
    for row,(x,y,z) in zip(t,unpack(p,t)[1]):
        a,b,c=(x+y)/2,(y+z)/2,(z+x)/2
        for r,s,u in [(x,a,c),(a,y,b),(c,b,z),(a,b,c)]:
            g.triangle(row[0],row[1],row[2:5],r,s,u)
    return g.output()

def dot(a,b):return np.einsum('ij,ij->i',a,b)
def relax(p,t,prices,penalty,maxiter):
    ix,_=unpack(p,t)
    ids=ix.ravel()
    i,j=t[:,0],t[:,1]
    offsets=2*t[:,5:].reshape((-1,3,4))[:,:,1:]
    def fun(w,once=False):
        x,y,z=(w.reshape(-1,3)[ix]+offsets).transpose(1,0,2)
        n=np.cross(y-x,z-x)
        l=np.sqrt(dot(n,n))
        area=l.sum()*.5
        vi=dot(x,n)/6
        vj=dot(x-2*t[:,2:5],n)/6
        vol=np.bincount(i,vi,8)-np.bincount(j,vj,8)
        err=vol-1
        if once:return area/4,err
        val=area+prices@err+penalty*.5*(err@err)
        d=prices+penalty*err
        pressure=(d[i]-d[j])[:,None]*n/6
        normal=.5*n/l[:,None]
        grad=np.stack([np.cross(v-u,normal)+pressure for v,u in [(y,z),(z,x),(x,y)]],axis=1).reshape(-1,3)
        dp=np.column_stack([np.bincount(ids,dx,len(p)) for dx in grad.T])
        return val,dp.ravel()
    result=minimize(fun,p.ravel(),jac=True,method='L-BFGS-B',
          options=dict(gtol=1e-10,ftol=1.e-14,maxiter=maxiter,maxcor=8))
    E,err=fun(result.x,True)
    assert abs(err.sum())<1e-11
    print(len(p),2*len(t),result.nit,'E %.11f err %.4g'%(E,max(abs(err))),flush=True)
    return result.x.reshape(-1,3),prices+penalty*err,E,err

def newton(p,t):
    for step in range(6):
        ix,r=unpack(p,t)
        x,y,z=r.transpose(1,0,2)
        i,j=t[:,0],t[:,1]
        n=np.cross(y-x,z-x)
        vi=dot(x,n)/6
        vj=dot(x-2*t[:,2:5],n)/6
        vol=np.bincount(i,vi,8)-np.bincount(j,vj,8)
        err=vol-1
        if max(abs(err))<1e-13:break
        q=np.zeros((8,len(p),3))
        for col in ix.T:
            np.add.at(q,(i,col),n/6)
            np.add.at(q,(j,col),-n/6)
        q=q[:-1].reshape(7,-1)
        p=p-(q.T@np.linalg.solve(q@q.T,err[:-1])).reshape(-1,3)
    quality=dot(n,sites[j]+2*t[:,2:5]-sites[i])
    print('repaired',np.linalg.norm(n,axis=1).sum()/8, 'vol.err',max(abs(err)),'min/max',min(quality)/max(quality))
    return p
if __name__=='__main__':
    p,t=start()
    price=np.array([-.12]*2+[.04]*6)
    for l,k in enumerate([10,18,45,90]):
        if l:p,t=refine(p,t)
        p,price,E,err=relax(p,t,price,3,k)
        p=newton(p,t)
        np.savez('step%d.npz'%l,p=p,t=t,price=price)
