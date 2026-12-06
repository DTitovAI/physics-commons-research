"""Exact supporting inequalities. NumPy integer checks for all 665,240 columns."""
import numpy as np
from proofcheck3 import *
def bound(B,w):
    assert len(w)==64 and w[0]==0 and all(type(k)==int and abs(k)<100000 for k in w)
    # 7 sqrt(7) times the vertex entries.
    T=np.array([token(i)for i in range(5)]+[token(i)for i in range(-4,0)],np.int32)
    ans=O;ww=np.array(w,dtype=np.int32)
    for i in range(0,len(B),16384):
        V=B[i:i+16384]
        a=T[:,0][V]@ww;b=T[:,1][V]@ww
        # A proposed maximum may be chosen approximately. Its dominance is then tested exactly.
        k=int(np.argmax(a.astype(float)+np.sqrt(7)*b))
        candidate=int(a[k]),int(b[k])
        if sign(sub(candidate,ans))>0:ans=candidate
        x=ans[0]-a.astype(np.int64);y=ans[1]-b.astype(np.int64)
        assert np.all(np.where(x>=0,(y>=0)|(x*x>=7*y*y),(y>0)&(7*y*y>=x*x)))
    return ans
def point(u,w):
    h=O
    for r,e in zip(u,w):h=add(h,scl(e,r))
    return prod(SCALE,h)
def run():
    W=load('separators');tree=load('tree')
    B=np.fromfile('basis.i8',dtype=np.int8).reshape(665240,64)
    assert len(W)==len(tree['nodes'])
    for path,w in zip(tree['nodes'],W):
        v=state(path);m=bound(B,w)
        rhs=point(v,w);delta=sub(rhs,prod(m,v[0]));assert sign(delta)>0
        print('state',path,'bound',m,'witness value',rhs,'divided by',v[0],'strict numerator gap',delta)
if __name__=='__main__':run()
