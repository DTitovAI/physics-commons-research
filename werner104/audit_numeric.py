"""Optional independent numerical diagnostics. Only verify_cover.py is part of the proof."""
import math, gzip, json
from pathlib import Path
import numpy as np
from functools import lru_cache
from itertools import combinations
from collections import Counter
R = .49
doc = json.loads(gzip.decompress(Path(__file__).with_name("sharp.json.gz").read_bytes()))
rng = np.random.default_rng(720261204)
def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)
@lru_cache(None)
def quadrature(n):
    """Numerically integrate without using any antiderivative from the verifier."""
    pts, wt = np.polynomial.legendre.leggauss(10)
    h = np.pi / (2*n)
    t = h*(np.arange(n)[:,None]*2+1+pts)
    f = h*(np.arange(2*n)[:,None]*2+1+pts)
    st, ct, sf, cf = np.sin(t), np.cos(t), np.sin(f), np.cos(f)
    def moment(a,b):
        return (np.outer((a*st)@wt,b@wt)*h*h/(4*np.pi)).ravel()
    o, p = np.ones_like(st), np.ones_like(sf)
    zz = moment(ct**2,p)
    return np.column_stack([moment(o,p),moment(st,cf),moment(st,sf),moment(ct,p),
                            moment(st**2,cf**2)-zz,moment(st**2,sf**2)-zz,
                            moment(st**2,sf*cf),moment(st*ct,sf),moment(st*ct,cf)])
def check_table(record):
    n, raw, ex = record
    g = np.eye(4)[raw]
    for k,a,b,c,d in ex:g[k] = np.array([a,b,c,d])/10**13
    m = g.T@quadrature(n)
    assert abs(m[:,0].sum()-1)<1e-12 and abs(m[:,1:4].sum(0)).max()<1e-12
    return m
tables = [check_table(w) for w in doc['witness']]
maxquad = max(abs(t[:,4:]).max() for t in tables)
print('Tables integrated with 10 x 10 Gauss-Legendre per cell:',len(tables))
print('Largest absolute traceless moment before correction: %.4g'%maxquad)
assert maxquad<2e-12
def coordinates(X):
    i,j = min(combinations(range(len(X)),2),key=lambda p:X[p[0]]@X[p[1]])
    a = np.rad2deg(np.arccos(np.clip(X[i]@X[j],-1,1)))/2
    if a>=79:return a,None
    x,z = unit(X[i]-X[j]),unit(X[i]+X[j])
    y = np.cross(z,x)
    rest = [u for k,u in enumerate(X) if k!=i and k!=j]
    if len(X)==3:
        b = np.rad2deg(np.arcsin(abs(rest[0]@x)))
        return a, (b,0.,b,0.)
    rest.sort(key=lambda u:np.arctan2(abs(u@y),-u@z))
    if rest[0]@x<0:x=-x
    if rest[0]@y<0:y=-y
    u,v=rest
    assert u@y>=0 and v@y<=0
    b,f,d,g=np.rad2deg([np.arcsin(u@x),np.arctan2(u@y,-u@z),np.arcsin(v@x),np.arctan2(-v@y,-v@z)])
    assert f<=g+1e-7 and f+g<=180.0000001
    return a,(b,f,d,g)
hits=Counter()
def stress(X):
    a,r=coordinates(X)
    if r is None:
        hits['hemisphere']+=1
        return math.sin(math.radians(a))*.5
    u=np.array((a,)+r)
    box=np.array([[54.,79.],[0,90],[0,90],[-90,90],[0,180]])
    assert (u>=box[:,0]-1.e-8).all() and (u<=box[:,1]+1.e-8).all()
    p=doc['tree']
    while type(p)==list:
        k,l,h=p
        m=np.mean(box[k])
        if u[k]<=m:box[k,1]=m;p=l
        else:box[k,0]=m;p=h
    assert p>=0
    a,b,f,d,g=np.deg2rad(u)
    S,C=np.sin,np.cos
    Y=np.array([[S(a),0,C(a)],[-S(a),0,C(a)],[S(b),C(b)*S(f),-C(b)*C(f)],[S(d),-C(d)*S(g),-C(d)*C(g)]])
    Z=Y[:len(X)]
    assert np.max(abs(np.sort((X@X.T).ravel())-np.sort((Z@Z.T).ravel())))<1e-7
    tab=tables[p];used=tab[:,0]>0
    val=np.sum(tab[used,1:4]*Y[used],axis=1)/(tab[used,0]+61*abs(tab[:,4:]).max())
    hits[str(len(X))+' labels']+=1
    return val.min()
def random_minimal(n):
    A=rng.normal(size=(n,n-1))
    q=np.linalg.svd(A.T,full_matrices=True)[-1][-1,:]
    B=unit(A*np.sign(q)[:,None])
    if n==3:B=np.column_stack((B,np.zeros(3)))
    return B
trine=unit(np.array([[1.,0,0],[-.5,3**.5/2,0],[-.5,-3**.5/2,0]]))
tetra=unit(np.array([[1.,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]]))
print('Trine and tetrahedral support ratios: %.9f %.9f'%(stress(trine),stress(tetra)))
worst=min(stress(random_minimal(n)) for n in (3,4) for _ in range(15000))
print('Smallest observed support ratio over 30000 random families: %.9f'%worst)
print('Branch counts including both symmetric cases:', dict(hits))
assert worst>R
u=np.sqrt(1-4**(-2/3));c=1/u
f=lambda z: np.sqrt(1-z*z)*(c*z-1)
X,W=np.polynomial.legendre.leggauss(128)
q=np.arccos(u);ang=(X+1)*q/2
corr=np.dot(W,np.sin(ang)**2*(c*np.cos(ang)-1))*q/2
v=3*np.sqrt(3)/8-c*np.sqrt(3)/(4*np.pi)+3*np.sqrt(3)/np.pi*corr
formula=3*np.sqrt(3)/8-3*np.sqrt(3)/(2*np.pi)*(np.arccos(u)-u*np.sqrt(1-u*u))
assert abs(v-formula)<1.e-12
print('Trine dual upper bound for the moment lemma alone: %.12f'%formula)
