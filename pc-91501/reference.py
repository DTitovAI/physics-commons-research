"""Independent small-D full-state calculation by distributing a column to its neighbors."""
if not __debug__:
    raise RuntimeError('run with assertions enabled')
from pathlib import Path as P
from itertools import combinations,product
import subprocess, math, shutil, tempfile
D=3
r=17221
q=2500
den=16*(D*q+r)
unit=2**27
def near(x):
    a,b=divmod(abs(x),den)
    return (a+(2*b>=den))*(1 if x>=0 else -1)
masks=[sum(1<<i for i in inds) for inds in combinations(range(8),4)]
states=[n for n in product(range(D+1),repeat=8) if sum(n)<=D]
wt={n:math.factorial(sum(n))//math.prod(map(math.factorial,n)) for n in states}
# Fermionic matrix elements directly via annihilation and creation.
def links(mask):
    for i in range(8):
        if mask>>i&1:
            l=mask^(1<<i)
            for j in ((i+1)%8,(i-1)%8):
                if l>>j&1:continue
                seam=abs(i-j)==7
                e=bin(l%2**i).count('1')+bin(l%2**j).count('1')+seam
                yield l|(1<<j),(-1)**e
assert all(s==1 for m in masks for _,s in links(m))
x={(m,n):unit*int(sum(n)==0) for m in masks for n in states}
K=11
work=P(tempfile.mkdtemp(prefix='reference-ap8-'))
s=P('iterate.cpp').read_text().replace('D=15,steps=510','D=3,steps=11').replace('bool out=(step==steps);','bool out=true;')
(work/'reduced.cpp').write_text(s)
subprocess.run([shutil.which('clang++') or 'g++','-std=c++17','-O2',str(work/'reduced.cpp'),'-o',str(work/'reduced')],check=True)
it=iter(subprocess.check_output([str(work/'reduced')],text=True).splitlines())
print(next(it))
T=0
for k in range(K+1):
    z=dict.fromkeys(x,0)
    for (m,n),a in x.items():
        if a==0:continue
        z[m,n]+=16*(D-sum(n))*a
        for mm,sg in links(m):z[mm,n]+=16*sg*a
        for i in range(8):
            S=(1 if m>>i&1 else -1)
            for j in [-1,1]:
                N=n[:i]+(n[i]+j,)+n[i+1:]
                if (m,N) in x:
                    z[m,N]+=S*(9 if j==-1 else 16*N[i])*a
    top=max(sum(wt[n]*abs(x[m,n]) for n in states if sum(n)==D) for m in masks)
    assert next(it)==f'step {k} {T} {top}'
    T+=top
    for d in range(D+1):
        a,b=0,0
        res={m:0 for m in masks}
        for (m,n),v in x.items():
            if sum(n)!=d:continue
            a+=wt[n]*v*z[m,n]
            b+=wt[n]*v*v
            res[m]+=wt[n]*abs(q*z[m,n]-den*v)
        assert next(it)==f'{d} {a} {b} {max(res.values())}'
    x={j:near(v*q) for j,v in z.items()}
assert next(it,None) is None
print('Full uncompressed column iteration vs 7 representatives, exact equality of all summaries at steps 0..11, degree 3,',len(x),'coefficients per step')
