"""Independent small-box tests for residual.cpp. Only standard Python and a C++17 compiler."""
import sys, os, tempfile, json, subprocess
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certify import payload, S, Q, bound
ROOT=Path(__file__).resolve().parent

def blank():
    return {'slabs':[{key:[[0]*9 for _ in range(9)] for key in ('cos','sin')} for s in range(100)]}

def data(obj):
    return json.dumps(obj).encode()

def run(exe,obj,k=8):
    p=subprocess.run([str(exe),str(k)],input=payload(data(obj)),capture_output=True,text=True,check=True)
    return list(map(int,p.stdout.split()))

def round_one(a):
    return (1 if a>=0 else -1)*int(abs(a)+F(1,2))
def up(x):return -(-x.numerator//x.denominator)

def independent(obj,K=8):
    # Direct forward scatter of *both* signs on a dictionary, in rational arithmetic.
    # Retained low modes have a uniform allowance even if not in the support.
    state={(1,0):(0,-S//2),(-1,0):(0,S//2)}
    ans=[]
    for slab in obj['slabs']:
        modes=[]
        for p in range(-4,5):
            for q in range(-4,5):
                a,b=[F(slab[t][4+p][4+q])/2 for t in ['cos','sin']]
                if a or b:
                    modes.extend([(p,q,a,-b),(-p,-q,a,b)])
        for _ in range(8):
            cur=state.copy()
            for j in range(1,12):
                D=defaultdict(lambda:[F(0),F(0)])
                for (x,y),(r,s) in cur.items():
                    if not (r or s):continue
                    D[x,y][0]-=F((x*x+y*y)*r,1000)
                    D[x,y][1]-=F((x*x+y*y)*s,1000)
                    for p,q,a,b in modes:
                        t=q*x-p*y
                        if not t:continue
                        D[x+p,y+q][0]+=t*(r*a-s*b)
                        D[x+p,y+q][1]+=t*(s*a+r*b)
                cur={}
                cost=2*((2*K+1)**2-1) if j<=10 else 0
                for (x,y),v in D.items():
                    a,b=[w/(80*j) for w in v]
                    if j<=10 and max(abs(x),abs(y))<=K:
                        r,s=round_one(a),round_one(b)
                        if r or s:
                            cur[x,y]=(r,s)
                            u,v=state.get((x,y),(0,0))
                            state[x,y]=(u+r,v+s)
                    else:
                        cost+=up(2*abs(a))**2+up(2*abs(b))**2
                ans.append(cost)
    # Allow one ceiling per signed wavevector, as in the C++ version.
    ans.append(sum(up(F(r*r+s*s,x*x+y*y)) for (x,y),(r,s) in state.items() if x or y))
    return ans

def main():
    assert __debug__
    with tempfile.TemporaryDirectory() as t:
        exe=Path(t)/'small'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2',str(ROOT/'residual.cpp'),'-o',str(exe)],check=True)
        obj=blank()
        trial=run(exe,obj)
        assert trial==independent(obj)
        # Compare to consecutive alternating partial sums through degrees 5 and 6 of exp(-1/100).
        from math import factorial
        e5=sum(F(-1,100)**i/factorial(i) for i in range(6))
        e6=e5+F(1,100)**6/factorial(6)
        cap=bound(data(obj),exe,8)
        assert e5<e6<=cap<e5+F(1,10**9)
        print('Zero flow: exact transcript and diffusion-only limit OK')
        # Blend axial and oblique directions of both phases, including boundary frequencies.
        obj['slabs'][-2]['cos'][4][5]=0.5
        obj['slabs'][-2]['sin'][8][1]=-0.03125
        obj['slabs'][-1]['sin'][6][6]=0.0625
        obj['slabs'][-1]['cos'][7][0]=0.015625
        got=run(exe,obj)
        assert got==independent(obj) and got[-1]!=trial[-1]
        print('Nonzero flow: all 8801 integers equal the full-plane rational calculation at K=8')
        for p,q,value in [(1,0,2),(-1,0,1),(0,0,1),(1,0,0.1),(1,0,2**-39)]:
            bad=blank()
            bad['slabs'][0]['cos'][4+p][4+q]=value
            try:payload(data(bad))
            except ValueError:continue
            raise AssertionError('invalid input accepted')
        print('Rejected budget, sign, constant, inexact and off-grid examples')
if __name__=='__main__':main()
