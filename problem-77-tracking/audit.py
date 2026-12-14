"""Exact arithmetic tests. Run with assertions enabled."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import subprocess,sys
if not __debug__:raise SystemExit("enable assertions")
def atan(d,n):
    return sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(n))
lo=32*atan(5,24)-8*atan(239,25)
hi=32*atan(5,25)-8*atan(239,24)
assert lo*2**55//1==226375608064910088 and -(-hi*2**55//1)==226375608064910089
assert F(6317,100000)*F(15829,1000)<1
assert 1+F(165002,100)*1000/15827 <120
assert 62*F(15829,1000)+1650+12*227<5500
def Zlow(x):
    return sum((-x)**j/factorial(j) for j in range(24))
assert sum(Zlow(F(134,10000)*c) for c in [F(15829,1000),143,227])>F(1003,1000)
print("PASS tau, time, tracking, strict entropy inequality")
def app(l,v):
    x,y,z=v
    return {"A":(y+41,x+31,1-z),"B":(1-y,x+57,z+39),"L":(x+4,y+4,z+4)}[l]
def act(w,p=(0,0,0)):
    for a in reversed(w):p=app(a,p)
    return p
def lin(w,p):return tuple(i-j for i,j in zip(act(w,p),act(w)))
E=[(1,0,0),(0,1,0),(0,0,1)]
def axes(w):return [lin(w,e) for e in E]
def check(w,k):
    assert axes(w)==E and act(w)==tuple(4*x for x in k)
for w,k in [('ABAB',(49,0,0)),('BABA',(0,49,0)),('BBBB',(0,0,39)),('ABBBABBB',(0,-13,0)),('BBABBBAB',(0,13,0))]:check(w,k)
def signs(w):return [lin(w[:j],(1,1,1)) for j in range(len(w))]
for w in ['ABBBABBB','BBABBBAB']:
    assert set(signs(w))==set(product((-1,1),repeat=3))
    for e in E:
        assert [sum(v) for v in zip(*(lin(w[:j],e) for j in range(8)))]==[0,0,0]
w='ABBBABBB'
assert [''.join('+' if x==1 else '-' for x in s) for s in signs(w)]=='+++ ++- +-- --- -+- -++ --+ +-+'.split()
print("PASS affine products, eight orientations, matrix sums")
def word(k):
    v=[k[0],k[1]+13,k[2]]
    alphabet=''
    for j,(cycle,n) in enumerate([('ABAB',49),('BABA',49),('BBBB',39)]):
        if v[j]%2:alphabet+=cycle;v[j]-=n
    N=max(map(abs,v))
    assert N%2==0 and N<=max(map(abs,k))+62
    counts={s:0 for s in signs(w)}
    for z in range(N):
        counts[tuple(1 if z<(N+x)//2 else -1 for x in v)]+=1
    return alphabet+''.join('L'*counts[s]+a for s,a in zip(signs(w),w))
for k in product(range(-5,6),repeat=3):check(word(k),k)
print("PASS 1331 winding examples")
if len(sys.argv)>1:
    data=Path(__file__).with_name('arcs.txt').read_text()
    def run(x):
        return subprocess.run([str(Path(sys.argv[1]).resolve())],input=x,text=True,capture_output=True)
    assert run(data).returncode==0
    for j,d in [(1,1),(307,8),(745,8),(6,1000000000)]:
        rows=data.splitlines()
        f=rows[j].split();f[0]=str(int(f[0])+d);rows[j]=' '.join(f)
        result=run('\n'.join(rows)+'\n')
        assert result.returncode==1 and 'FAIL' in result.stderr
    print("PASS valid input and four rejected perturbations")
