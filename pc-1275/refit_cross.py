"""Check the alternatives in Section 5 by matrix propagation and orthogonal regression.
Uses only the tabulated points. Times are in microseconds. Enable assertions.
"""
import cmath
import csv
from math import cos, sin, pi, hypot, sqrt, fsum
from pathlib import Path

with Path(__file__).with_name('points.csv').open() as f:
    src=list(csv.DictReader(f))
omega=2*pi*.818

def design(b,g):
    def step(v):
        acc=list(v)
        x,y,z=v
        for k in range(1,26):
            x,y,z=((-g*x-b*y)/(10*k),(b*x-g*y+omega*z)/(10*k),-omega*y/(10*k))
            acc=[a+d for a,d in zip(acc,(x,y,z))]
        return acc
    v=(0.,0.,1.)
    for _ in range(14):
        yield v[2],v[1]
        v=step(v)

def norm(cols):
    a=fsum(z.real**2 for z in cols)
    c=fsum(z.imag**2 for z in cols)
    b=fsum(z.real*z.imag for z in cols)
    return sqrt((a+c+hypot(a-c,2*b))/2)

def fit(sample,obs):
    cols=list(zip(*[(1,x,y) for x,y in sample]))
    assert len(obs)==len(cols[0])
    q=[]
    tri=[[0.]*3 for i in range(3)]
    for j,col in enumerate(cols):
        v=list(col)
        for i,u in enumerate(q):
            tri[i][j]=fsum(x*y for x,y in zip(v,u))
            v=[a-tri[i][j]*b for a,b in zip(v,u)]
        tri[j][j]=hypot(*v)
        q.append([a/tri[j][j] for a in v])
    coeff=[sum(a*z for a,z in zip(u,obs)) for u in q]
    for j in (2,1,0):
        coeff[j]=(coeff[j]-sum(tri[j][k]*coeff[k] for k in range(j+1,3)))/tri[j][j]
    err=[val-sum(x*z for x,z in zip(row,coeff)) for row,val in zip(zip(*cols),obs)]
    return norm(coeff[1:]),norm(err)/sqrt(len(err))

targets={'G':[(.8452,.5830),(1.0060,.4947),(.8640,.5825)],
         'V':[(.8272,.4901),(1.0037,.5040),(.8608,.4444)]}
for line,expect in targets.items():
    def obs(scan):
        return [cmath.rect(float(r['voltage_nV']),float(r['phase_rad'])) for r in src
                if r['scan']==scan and r['line']==line]
    pump=[(cos(i*pi/6),sin(i*pi/6)) for i in range(12)]
    scale,err=fit(pump,obs('pump'))
    assert err<.60
    for (b,g),(ratio,error) in zip([(0.,0.),(0.,.5),(1.,0.)],expect):
        gain,res=fit(design(b,g),obs('delay'))
        assert round(gain/scale,4)==ratio and round(res,4)==error
        print('%s b=%.1f gamma=%.1f gain ratio=%.4f directional error=%.4f nV'%(line,b,g,gain/scale,res))
print('All six entries agree at the precision of the table. Same digitized observations.')
