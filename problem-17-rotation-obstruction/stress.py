"""Separate floating checks using unfolded angles. The rigorous checks are in verify.py."""
import json,math
from pathlib import Path
from random import Random
from math import pi,cos
rng=Random(17)
D=json.loads(Path(__file__).with_name("cert.json").read_text())
for s in ['3','8','11']:
    a,h,*B=D["pair"][s]
    left=100
    for j in range(20001):
        t=j*pi/20000
        P=(a+1000+sum(b*cos(k*t) for k,b in enumerate(B,1)))/10**7
        left=min(left,P-max(0,1+h*(cos(t)-cos(t)**2)/10**7))
    print('pair',s,'minimum residual > 0.00009',left>0.00009)
    assert left>0.00009
for m in [5,7]:
    row=D['triple'][str(m)]
    def weight(a,b):
        x=abs(math.remainder((a-b)*m,2*pi))*40/pi
        i=min(39,int(x))
        return (row[i]+(row[i+1]-row[i])*(x-i))*1e-5
    def edge(x,y,z,flat):
        L=0.6 if flat else (weight(x,z)+weight(y,z))*0.5
        value=0.
        for j in range(m):
            c=cos(x-y+2*j*pi/m)
            value+=max(0,L+c-c*c)
        return value/m-.69*L
    def gap(a,b,c,flat=False):
        return (edge(a,b,c,flat)+edge(c,a,b,flat)+edge(b,c,a,flat))/3
    peak=max(gap(*(rng.uniform(-pi,pi) for _ in range(3))) for k in range(20000))
    assert peak<-.0005
    failed=max(gap(0,a*pi/m,b*pi/m,True) for a in [0,1] for b in [0,1])
    assert failed>0
    print('triple',m,'20000 unfolded random samples passed, constant-price control rejected')
x=(Path(__file__).parent/'submission/graph.txt').read_text().splitlines()
assert x[:2]==['n 512','nonedges']
holes=set(tuple(map(int,p.split())) for p in x[2:])
assert len(holes)==len(x)-2 and all(0<=i<j<512 for i,j in holes)
N=[]
for i in range(512):
    adj=[j for j in range(512) if i!=j and tuple(sorted((i,j))) not in holes]
    N.append(len(adj))
    cnt=[0]*16
    for j in adj:cnt[(j//32-i//32)%16]+=1
    for j in range(1,8): assert cnt[j]==cnt[-j]
assert N==[348]*2+[349]*510
print('degree and opposite-count checks passed')
