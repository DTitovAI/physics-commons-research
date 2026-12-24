"""Two-by-two, two-dimensional Q8 toy model. Exact normalization check only."""
from itertools import product
from fractions import Fraction as F
import json
# Elements 1,i,j,k and negatives. Weights 2^(1+half trace).
G=(1,2,3,4,-1,-2,-3,-4)
table=((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
def m(a,b):
    return (1 if a*b>0 else -1)*table[abs(a)-1][abs(b)-1]
def inv(a):return a if abs(a)==1 else -a
def sc(a):return a if abs(a)==1 else 0
def overlap(a,b):return sc(m(inv(a),b))
def w(a,b):return 1<<(1+overlap(a,b))
def kernel(x,y):return w(x[0],y[0])*w(x[1],y[1])
def act(g,a):return m(m(g[0],a),inv(g[1]))
def transform(g,x):return (act(g,x[0]),act(g[::-1],x[1]))
S=list(product(G,repeat=2))
rot={(g,x):transform(g,x) for g in S for x in S}
# On the normalized matrix fiber the real quaternion basis gives the same
# trace as its complexification. This is the defining matrix representation.
tensors={}
for g in S:
    tensors[g]=tuple((4*(j-1)+abs(t)-1,1 if t>0 else -1)
        for j in (1,2,3,4) for t in [act(g,j)])
    assert sum(v for k,v in tensors[g] if k%5==0)==4*sc(g[0])*sc(g[1])
# Period 2 means that we can compare squared Frobenius norms of the
# projected operators to explicit temporal-gauge integrals with one seam.
Z=Ztw=pair=loop=Asq=Bsq=insert=0
for x,y in product(S,repeat=2):
    a=ins=0
    B=[0]*16
    k=kernel(x,y)
    for g in S:
        gx=rot[g,x]
        z=k*kernel(y,gx)
        Z+=z
        Ztw+=k*kernel(y,(-gx[0],gx[1]))
        pair+=z*4*sc(g[0])*sc(g[1])
        loop+=z*overlap(x[0],y[0])
        gy=rot[g,y]
        t=kernel(x,gy)
        a+=t
        ins+=t*overlap(x[0],gy[0])
        for j,v in tensors[g]:B[j]+=v*t
    Asq+=a*a
    Bsq+=sum(v*v for v in B)
    insert+=a*ins
assert (Asq,Bsq,insert)==tuple(len(S)*v for v in (Z,pair,loop))
assert 0<Ztw<Z and 0<pair and 0<loop
assert 4*Bsq!=len(S)*pair and 4*insert!=len(S)*loop
odd=F(Z-Ztw,2*Z)
assert F(loop,Z)**2<=F(pair,Z)
assert F(pair,Z)**2<=64*odd
print(json.dumps(dict(ordinary=Z,twisted=Ztw,odd=str(odd),
     W=str(F(loop,Z)),two_charge_ratio=str(F(pair,Z)),
     projected_seam_identities=3),sort_keys=True))
