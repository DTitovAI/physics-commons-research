"""Numerical cross-check of normalized formulas. The proof uses check.cpp alone."""
import math
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from scipy.special import betainc,betaincinv

def direct(s,r,c):
    a=s*(1-r)/2
    b=s*(1+r)/2
    w=math.sin(math.pi*a)*math.cos(math.pi*b)/math.sin(math.pi*s)
    t=(1-r)*(1+c*s*r)/2
    G=math.log(betainc(a,b,t)/(.75-w/2))/r
    H=math.log(betainc(1-2*a,1-2*b,t)/w)/(s*r)
    return G,H

S=2**44
xy=[(i,j) for i in range(1,33) for j in range(1,64)]
with TemporaryDirectory() as d:
    exe=str(Path(d)/'test')
    run(['c++','-O2','-std=c++17','check.cpp','-o',exe],check=True)
    data=''.join(f'{i*S//64} {j*S//64}\n' for i,j in xy)
    out=check_output([exe,'sample'],input=data,text=True).splitlines()
assert len(out)==len(xy)
for (i,j),line in zip(xy,out):
    g0,g1,h0,h1=[int(x)/S for x in line.split()]
    s=i/64
    r=j/64
    a=s*(1-r)/2
    b=s*(1+r)/2
    G,H=direct(s,r,2/3)
    assert g0-1e-8<G<g1+1e-8 and h0-1e-8<H<h1+1e-8,(i,j,g0,G,g1,h0,H,h1)
    w=math.tan(math.pi*a)/(math.tan(math.pi*a)+math.tan(math.pi*b))
    P=betainc(a,b,betaincinv(1-2*a,1-2*b,w))
    assert P>.75-w/2
print('Direct CDF and inverse-CDF cross-checks passed',len(xy))
assert direct(.5,.14,.5)[0]<0
assert direct(.32,.002,.75)[1]>0
print('Negative controls passed for two changes to the separating parameter')
