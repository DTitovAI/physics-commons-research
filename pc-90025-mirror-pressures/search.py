"""Optional multiplier search. Use certificate.py and audit.py for the proof.
Python with numpy, cvxpy and Clarabel. Writes only to a temporary directory.
"""
import cvxpy as cp
import numpy as np
import json
from tempfile import TemporaryDirectory
from pathlib import Path
def solve(folder,mu=0.,n=28,m=6,nw=5,mode='linear',printout=True):
    la=0 if mu==0 else 1/(120*mu)
    alpha=cp.Variable()
    beta=cp.Variable()
    A=alpha+3*la
    B=beta+3*la
    z=cp.Variable((n,nw))
    b=cp.Variable(n)
    g=cp.Variable(n)
    t0=cp.Variable()
    y1=cp.Variable(n,nonneg=True) if mode=='free' else cp.Variable(nonneg=True)*np.ones(n)
    T=(cp.cumsum(y1)-y1*.5)/(2*n)
    d=(np.arange(n)+.5)/(2*n)
    V=cp.Variable()
    constraints=[cp.bmat([[A+t0,-t0/2],[-t0/2,B-V]]) >> 0,z>=-la/2.5**2]
    def major(h,Y,budget,D):
        r=budget*h**3
        constraints.append(cp.SOC(D+r,cp.vstack([*Y,D-r]),axis=0))
    for h in np.linspace(1.,2.5,m):
        a=h**3
        X=d-g*a
        t=cp.Variable(n)
        for j in range(n):
           constraints.append(cp.bmat([[A+t0,-t0/2,X[j]/2],[-t0/2,B,-T[j]/2],[X[j]/2,-T[j]/2,a*t[j]]]) >> 0)
        for l in range(nw):
            w=(l+.5)/nw*.25
            for s in [-1,1]:
                major(h,[h*beta-b+s*w*y1],z[:,l]+la/h-t,V)
                major(h,[X-T,alpha*(h-1)/2+beta*(h+1)/2-b+s*w*y1],z[:,l]+la*(h+1)/(2*h**2),A+B)
    p=cp.Problem(cp.Minimize(120*cp.sum(z)/(n*nw)),constraints)
    p.solve(solver='CLARABEL')
    print(mu,mode,'min',p.value,alpha.value,beta.value,t0.value)
    if printout:print(np.round(np.array([d,b.value,g.value,T.value,y1.value,z.value.mean(axis=1)*120]).T[::max(1,n//9)],5))
    np.savez(folder/("sol"+str(mu)+mode+".npz"),d=d,b=b.value,g=g.value,T=T.value,t=y1.value,a=alpha.value,c=beta.value,e=t0.value,z=z.value)

def generate(folder):
    out = {}
    for mu in (0,.35):
        solve(folder,mu,50,2,10,'free',False)
        x = np.load(folder/('sol'+str(mu)+'free.npz'))
        def verts(s,odd=False):
           v=x[s]
           first=(0 if odd else v[0])
           return np.round(np.r_[first,.5*(v[1:]+v[:-1]),(3*v[-1]-v[-2])/2]*10**7).astype(int).tolist()
        out['friction' if mu else 'load']={'global':[round(10**7*float(x[k])) for k in ['a','c','e']],
        'g':verts('g',True),'b':verts('b'),'slope':np.round(np.maximum(x['t'],0)*10**7).astype(int).tolist()}
    return out


if __name__ == '__main__':
    with TemporaryDirectory() as folder:
        fresh = generate(Path(folder))
    reference = json.loads(Path(__file__).with_name('multipliers.json').read_text())
    print('Identical rounded table:',fresh == reference)
    if fresh != reference:
        print('Floating solver output can vary. The exact checkers use the supplied table.')
