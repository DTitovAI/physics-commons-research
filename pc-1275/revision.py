"""PC-1275. Section 4–5 sensitivity checks on the published digitization."""
from pathlib import Path
import csv, cmath, math
from math import pi, sin, cos, exp, sqrt
with Path(__file__).with_name('points.csv').open() as f:
    rows=list(csv.DictReader(f))
def mean(z):return sum(z)/len(z)
def center(z):
    m=mean(z)
    return [t-m for t in z]
def rms(z):return sqrt(mean([abs(u)**2 for u in z]))
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def diff(u,v):return [a-b for a,b in zip(u,v)]
def data(q,c,phase=False):
    d=[r for r in rows if r['scan']==q and r['line']==c]
    assert [int(r['j']) for r in d] == list(range(12 if q=='pump' else 14))
    a=[float(r['phase_rad']) for r in d]
    if phase:return a
    return [cmath.rect(float(r['voltage_nV']),t) for r,t in zip(d,a)]
def op(z): # columns are complex representations of real 2-vectors
    return sqrt((sum(abs(u)**2 for u in z)+abs(dot(z,z)))/2)
def fit(design,obs):
    x,y=map(center,zip(*design))
    z=center(obs)
    a,b,c=dot(x,x),dot(x,y),dot(y,y)
    assert a*c>b*b
    u=(c*dot(x,z)-b*dot(y,z))/(a*c-b*b)
    v=(a*dot(y,z)-b*dot(x,z))/(a*c-b*b)
    err=[s-u*i-v*j for s,i,j in zip(z,x,y)]
    assert max(abs(dot(x,err)),abs(dot(y,err)),abs(sum(err)))<1e-11
    return op([u,v]),rms(err),op(err)/sqrt(len(z))
omega=2*pi*.818
times=[j/10 for j in range(14)]
phi=[j*pi/6 for j in range(12)]
def delay(b,g,t):
    assert not b*g
    w=sqrt(omega**2+b*b-g*g/4)
    if g:
        return (exp(-g*t/2)*(cos(w*t)+g*sin(w*t)/(2*w)),
                exp(-g*t/2)*omega*sin(w*t)/w)
    return (1+omega**2*(cos(w*t)-1)/w**2,omega*sin(w*t)/w)
slopes=[]
for line in "GV":
    ref=fit([(cos(p),sin(p)) for p in phi],data('pump',line))
    print(line,'pump op gain, RMS, directional',*('%.7f'%a for a in ref))
    for b,g in [(0,0),(0,.5),(1,0)]:
        gain,err,d=fit([delay(b,g,t) for t in times],data('delay',line))
        print(line,b,g,'gain ratio, RMS, directional','%.7f %.7f %.7f'%(gain/ref[0],err,d))
        assert gain/ref[0]<1.10
    slopes.append(dot(center(phi),data('pump',line,True))/dot(center(phi),center(phi)))
mult=(slopes[0]-slopes[1])/2
obs=[u/2 for u in diff(data('delay','V',True),data('delay','G',True))]
def test(k):
    e=[z-k*omega*t for z,t in zip(obs,times)]
    alt=[rms([u-v for j,u in enumerate(e) if j!=i]) for i,v in enumerate(e)]
    print('slope %.7f centered RMS %.7f all origins'%(k,rms(center(e))),*('%.7f'%x for x in alt))
    return alt
a,c=test(1),test(mult)
wins=sum(u<v for u,v in zip(a,c))
print('unit wins',wins,'of',len(a))
assert wins==10 and round(c[0],3)==.138 and round(a[0],3)==.184

