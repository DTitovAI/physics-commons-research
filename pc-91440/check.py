"""Validate Legendre constants by rational arithmetic, then check all spacing intervals."""
from fractions import Fraction as Q
from pathlib import Path
import re,subprocess,tempfile,os
root=Path(__file__).resolve().parent
source=root/'enclose.cpp'
text=source.read_text()
def parse(name):
    return list(map(Q,re.search(r'const double '+name+r'\[8\]=\{([^}]+)\}',text)[1].split(',')))
def poly(x):
    prev,value=Q(0),Q(1)
    for n in range(1,17):
        prev,value=value,((2*n-1)*x*value-(n-1)*prev)/n
    return value,prev
nodes,weights=parse('z'),parse('w')
assert len(nodes)==len(weights)==8
err=Q(1,10**15)
assert all(a+2*err<b for a,b in zip([0]+nodes,nodes+[1]))
for z,w in zip(nodes,weights):
    l,r=z-err,z+err
    assert poly(l)[0]*poly(r)[0]<0
    for j in range(80):
        m=(l+r)/2
        if poly(l)[0]*poly(m)[0]<0:
            r=m
        else:
            l=m
    # Weight at root zeta equals 2(1-zeta^2)/(16 P_15(zeta))^2.
    m=abs(poly(l)[1])
    delta=225*(r-l)  # Markov bound for P_15
    assert m>delta
    assert w-err<2*(1-r*r)/(16*(m+delta))**2
    assert 2*(1-l*l)/(16*(m-delta))**2<w+err
print('16-point rule checked by rational brackets',flush=True)
with tempfile.TemporaryDirectory() as td:
    exe=Path(td)/'enclose'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-ffp-contract=off',
                    '-fno-fast-math','-UNDEBUG',str(source),'-o',str(exe)],check=True)
    subprocess.run([str(exe)],check=True)
