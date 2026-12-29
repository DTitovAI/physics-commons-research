"""Alternate partition, enclosure precision, negative control and geometry tests."""
import sys, types
from pathlib import Path
from math import sin, cos, sqrt, pi, atan2, atan, tan, hypot
assert __debug__
def load(name,old,new):
    src=Path(name+'.py').read_text()
    assert src.count(old)==1
    m=types.ModuleType(name)
    sys.modules[name]=m
    exec(compile(src.replace(old,new),name+'.py','exec'),m.__dict__)
    return m
i=load('intervals','S = 10**22','S = 10**20')
c=load('check','l//step//2','l//step//3')
assert c.prove(12,12,100000,100000,16)
assert c.prove(4,100000,100000,100000,28)
backup=c.coupled
c.coupled=lambda *args:i.I(0)
assert not c.prove(4,100000,100000,100000,28)
c.coupled=backup
print('Control: deleting the common-projection charge loses (4,100000,100000).')
# An angle in (-pi/2,pi/2) measured from the transverse direction
# becomes an angle with tangent divided by the distance factor.
def arc(t,L):return atan2(sin(t),L*cos(t))
count=0
for L in (1,1.04,1.5,3,11,1000):
    for W in (1.01,1.3,2,3,1001):
        m=1
        if m*L<=W:B=0
        else:
            th=atan(sqrt((m*L*L-W*L)/(W*L-m)))
            B=m*th-W*arc(th,L)
        for k in range(1,60):
            y=pi*k/120
            for j in range(61):
                s=pi*j/120
                psi=(arc(s+y,L)-arc(s-y,L))/2
                if s>=min(y,pi/2-y)-1e-14:
                    assert W*psi-m*y+B/2>=-1e-10
                    count+=1
print('Bad-inclination spot tests',count)
c.main()
