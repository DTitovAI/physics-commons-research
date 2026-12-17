"""Optional independent replay of Goel Appendix A.1 on the pinned public data.
Supply geometry.json and cert_q5_f12_6918.json.gz as the two arguments.
Data attributed to Goel and Eriksson. No data fetched or executed here.
"""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction
from itertools import chain
import gzip, json, sys
import numpy as np

if not __debug__:
    raise SystemExit("Assertions required")
geom, raw = [Path(x).read_bytes() for x in sys.argv[1:]]
assert sha256(geom).hexdigest()=='168b64a83a8aab91ed61b918e96b4c8cc226540e4bb0569d2c039ac819ce27a4'
assert sha256(raw).hexdigest()=='0fb3c2679da70984661caf28b1f2928a27bdce668cd3eeb8f3ddb02dca9dd7a6'
g=json.loads(geom)
a=json.loads(gzip.decompress(raw))
n=721
s=g['scale']
assert s==10**12
X=np.array(g['sites'],dtype=object)
assert X.shape==(n,3) and all(type(t) is int for t in X.flat)
Y=np.vstack([X,-X])
G=np.array(g['actions'],dtype=np.int64)
assert G.min()>=0 and G.max()<2*n
assert (np.sort(G%n,axis=1)==np.arange(n)).all()
G=np.hstack([G,(G+n)%(2*n)])
I=np.arange(2*n)
L=[I]
seen={I.tobytes()}
for p in L:
    for q in G:
        z=q[p]
        if z.tobytes() not in seen:
            seen.add(z.tobytes())
            L.append(z)
            assert len(L)<=120
assert len(L)==120
tri=set(tuple(sorted(p[j] for j in face)) for p in L for face in a['exact_facet_reps'])
assert len(set(map(tuple,Y)))==2*n and len(tri)==4*n-4
m=Fraction(10)
for i,j,k in tri:
    u,v=Y[j]-Y[i],Y[k]-Y[i]
    N=np.array([u[t-2]*v[t-1]-u[t-1]*v[t-2] for t in range(3)],dtype=object)
    if Y[i]@N<0:N=-N
    d=Y[i]@N
    assert d>0
    scores=Y@N
    assert np.all(scores<=d) and sum(scores==d)==3
    m=min(m,Fraction(d*d,(N@N)*s*s))
assert m>=Fraction(996557,10**6)
print('facets',len(tri),'inradius squared',m)
# Use signed int64 for each sum of absolute size <= 240 * 10^12.
w,U,V=zip(*a['atoms'])
assert all(type(z) is int and z>0 for z in w) and sum(w)==s
def signs(Z):
    rows=np.stack([np.frombuffer(bytes.fromhex(row),dtype=np.uint8) for row in Z])
    return 2*np.unpackbits(rows,axis=1,bitorder='little')[:,:n].astype(np.int64)-1
M=np.einsum('ai,aj->ij',signs(U)*np.array(w)[:,None],signs(V),optimize=False)
T=M+M.T
B=np.block([[T,-T],[-T,T]])
Z=np.zeros((n,n),dtype=np.int64)
for p in L:
    Z+=B[np.ix_(p[:n],p[:n])]
den=2*len(L)*s
E=6918*den*(X@X.T)-10000*(s*s)*Z.astype(object)
res=Fraction((E*E).sum(),(10000*den*s*s)**2)
print('atoms',len(w),'residual squared',res)
assert res<=Fraction(8,10000)**2
assert Fraction(6918,10000)*m/(1+Fraction(8,10000))>Fraction(6888,10000)
print('verified projective input 0.6888')
