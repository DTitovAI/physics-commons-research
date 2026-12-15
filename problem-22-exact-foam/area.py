"""Check volumes, face pairing and normalized area independently of the benchmark.
Embedding is checked separately by the official verifier.
"""
from collections import Counter
from math import isqrt
from pathlib import Path
import json
from hashlib import sha256
if not __debug__:raise SystemExit('Enable assertions')
def diff(a,b):return tuple(x-y for x,y in zip(a,b))
def cross(a,b):
    x,y,z=a
    l,m,n=b
    return y*n-z*m,z*l-x*n,x*m-y*l
def dot(a,b):return sum(x*y for x,y in zip(a,b))
root=Path(__file__).resolve().parent
S=2**27
for name,target in [('compact',528847128554056),('submission',528837188342948)]:
    raw=(root/name/'foam.json').read_bytes()
    print(name,sha256(raw).hexdigest())
    data=json.loads(raw)
    assert data['lattice']==[[2*S,0,0],[0,2*S,0],[0,0,2*S]]
    assert len(data['cells'])==8
    P=data['vertices']
    assert len(set(tuple(a%(2*S) for a in x) for x in P))==len(P)
    def coord(v):
        k,*h=v
        assert 0<=k<len(P) and len(h)==3 and max(map(abs,h))<=3
        return tuple(x+2*S*y for x,y in zip(P[k],h))
    def key(a,b,c):
        a,b,c=min((a,b,c),(b,c,a),(c,a,b))
        h=tuple((x//(2*S))*(2*S) for x in a)
        return diff(a,h),diff(b,h),diff(c,h)
    T=10**23
    lo=0
    pairs=Counter()
    for cell in data['cells']:
        vol=0
        for face in cell:
            a,b,c=map(coord,face)
            n=cross(diff(b,a),diff(c,a))
            assert dot(n,n)>0
            lo+=isqrt(dot(n,n)*T*T)
            vol+=dot(a,n)
            pairs[key(a,b,c)]+=1
        assert vol==6*S**3
    assert all(pairs[a,c,b]==v==1 for (a,b,c),v in pairs.items())
    div=16*T*S*S
    assert target*div<lo*10**14 and (lo+len(pairs))*10**14<(target+1)*div
    print(len(P),'periodic vertices,',len(pairs),'triangles. All eight volumes exact.')
    print('Area strictly between',target,'and',target+1,'in units of 1e-14.')
