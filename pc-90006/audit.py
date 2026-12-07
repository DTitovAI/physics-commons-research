"""Second upper-bound replay. Rebuild orbits from a direct loop over velocities.
Different scaling, cap rounding, tree traversal, and moment target implementation.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
from math import prod
import json,gzip
if not __debug__: raise RuntimeError('Assertions must be on')
root=Path(__file__).resolve().parent
allvel=defaultdict(list)
for x,y,z in product(range(-6,7),repeat=3):
    a,b,c=x*x,y*y,z*z
    allvel[tuple(sorted((abs(x),abs(y),abs(z))))].append(
        [1,a,a*a,a*b,a**3,a*a*b,a*b*c,a**4,a**3*b,a*a*b*b,a*a*b*c])
orbits=sorted(allvel)
M=[list(map(sum,zip(*allvel[k]))) for k in orbits]
q=[len(allvel[k]) for k in orbits]
win={orbits.index(tuple(t)) for t in json.loads((root/'submission/submission.json').read_text())['shells']}
assert len(win)==13 and sum(q[j] for j in win)==145
def mul(v,u):return sum(map(int.__mul__,v,u))
S=10**20
D=10**12
H=10**30
def gauss(t):
    return [D,t*10**9,3*t*t*10**6,t*t*10**6,15*t**3*1000,3*t**3*1000,t**3*1000,
            105*t**4,15*t**4,9*t**4,3*t**4]
# Literal interval coverage is derived from the probe lists. No fixed box schedule.
coverage=[]
def replay(path):
    rec=json.loads(gzip.decompress(path.read_bytes()))
    ts=rec['ts']
    assert all(type(i) is int and i>0 for i in ts)
    # In units of 1/(3859*1000). lo=max(probes)/3.859 and hi=min(probes).
    lo=max(ts)*1000
    hi=min(ts)*3859
    assert lo<hi
    coverage.append((lo,hi))
    assert len(rec['caps'])==len(ts)
    caps=[]
    for t,rows in zip(ts,rec['caps']):
        assert len(rows)==84
        bounds=[]
        for j,row in enumerate(rows):
            assert len(row)==11 and all(type(a) is int for a in row)
            col=[mul(row,col) for col in M]
            assert min(col)>=0 and col[j]>0
            num=mul(gauss(t),row)
            assert num>=0
            bounds.append(1+num*(H//D)//col[j])
        caps.append(bounds)
    stack=[(rec['tree'],[None]*84)]
    reach=0
    while stack:
        node,fix=stack.pop()
        if type(node) is list:
            j,left,right=node
            assert type(j) is int and 0<=j<84 and fix[j] is None
            for flag,child in enumerate([left,right]):
                z=list(fix)
                z[j]=flag
                stack.append((child,z))
            continue
        base=sum(n for n,f in zip(q,fix) if f==1)
        if base>150:continue
        if node=='endpoints':
            L=[0,0,0,0,0,-12,12,0,1,2,-3]
            U=[0,13932808704,-4741025184,2746848384,338644656,-63390880,-794999240,-6047226,6759501,-17949785,54109790]
            possible={j for j in range(84) if fix[j]==1 or (fix[j] is None and base+q[j]<=150)}
            assert min(mul(row,M[j]) for row in (L,U) for j in possible)>=0
            if hi>=3859*1000 and lo<=3860*1000:
                assert {j for j,f in enumerate(fix) if f==1}==win==possible
                reach+=1
            continue
        assert type(node) is int and node<0
        weights=rec['leaves'][-node-1]
        assert len(weights)==len(ts)
        budget=[0]*84
        need=0
        for t,y,U in zip(ts,weights,caps):
            assert len(y)==11 and all(type(a) is int for a in y)
            need+=mul(gauss(t),y)*(H//D)
            if any(y):
                for j,col in enumerate(M):
                    budget[j]+=max(0,mul(col,y))*U[j]
        # Contributions of forced columns and excess over cost for free columns.
        rhs=(150-base)*H*S
        for j,f in enumerate(fix):
            if f==1:rhs+=budget[j]
            if f is None:rhs+=max(0,budget[j]-q[j]*H*S)
        assert need>rhs
    print(path.name,'optimal-support terminal nodes',reach,flush=True)
    return reach
if __name__=='__main__':
    total=sum(replay(f) for f in sorted(root.glob('box*.json.gz')))
    upper=697*3859
    for l,r in sorted(coverage):
        assert l<=upper
        upper=max(r,upper)
    assert upper>=4336*1000 and total>0
    print('PASS  direct velocity enumeration, alternative integer scaling, recomputed interval coverage.')
