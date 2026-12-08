"""Verify the support proof's finite parts and the raw tensor by two routes."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from math import comb
from collections import Counter
from hashlib import sha256
import json, subprocess, sys
root=Path(__file__).resolve().parent
def run(file):
    p=subprocess.run([sys.executable,'-I',str(root/file)],check=True,capture_output=True,text=True)
    assert not p.stderr
    print(p.stdout,end='')
path=root/'submission'/'code.json'
assert path.is_file()
raw=path.read_bytes()
js=json.loads(raw)
assert set(js)=={'n','real'} and js['n']==6 and len(js['real'])==1
v=js['real'][0]
assert len(v)==65536 and set(v)=={-1,0,1} and all(type(x)==int for x in v)
C={tuple((p>>(2*i))&3 for i in reversed(range(8))):x for p,x in enumerate(v) if x}
assert len(C)==512 and set(Counter(z[:2] for z in C).values())=={32}
print('code.json sha256',sha256(raw).hexdigest())
print('Raw nonzero amplitudes',len(C),'per logical word',32)
def project(x,s):
    return tuple(x[i] for i in s)
# Compute sparse Gram matrices without any use of the binary generator.
for S in combinations(range(2,8),2):
    rows=(0,1)+S
    cols=tuple(i for i in range(2,8) if i not in S)
    lined={}
    for x,y in C.items():
        lined.setdefault(project(x,cols),[]).append((project(x,rows),y))
    assert len(lined)==256 and all(len(t)==2 for t in lined.values())
    gram=Counter()
    for vals in lined.values():
        for i,a in vals:
            for j,b in vals:gram[i,j]+=a*b
    assert sum(i==j for i,j in gram)==256
    assert all(a==2*(i==j) for (i,j),a in gram.items())
print('All 15 raw matrix Grams equal 2 I_256')
for q in [2,3,4,5,6,7,8,11,16,64]:
    n=q+2
    h=lambda x:(x-1)*(x-2)
    avg=sum(F(h(j)*comb(n,j)*(q-1)**(n-j),q**n) for j in range(n+1))
    c=F(q*q-q+2,q*(q+1))
    assert avg*q*q/h(n)==c<1
    if q==4:assert c==F(7,10)
print('Moment identity spot checks passed. General formula is proved in proof.md.')
run('encode.py')
