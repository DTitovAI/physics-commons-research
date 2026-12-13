"""Trace both orientations of the middle Hugoniot arc, a diagnostic only."""
from pathlib import Path
import contextlib,io,math,runpy
assert __debug__
with contextlib.redirect_stdout(io.StringIO()):
    src=runpy.run_path(str(Path(__file__).with_name('check.py')))
def numeric(p):return [(k,float(x)) for k,x in p.items()]
def evals(ps,U):
    tables=[[x**j for j in range(18)] for x in U]
    A,B,C=tables
    return [math.fsum(c*A[i]*B[j]*C[k] for (i,j,k),c in p) for p in ps]
def solve(M,b):
    a=[row+[v] for row,v in zip(M,b)]
    for j in range(3):
        k=max(range(j,3),key=lambda i: abs(a[i][j]))
        a[j],a[k]=a[k],a[j]
        s=a[j][j]
        assert abs(s)>1.e-6
        a[j]=[v/s for v in a[j]]
        for i in range(3):
            if i!=j:
                v=a[i][j]
                a[i]=[u-v*w for u,w in zip(a[i],a[j])]
    return [row[3] for row in a]
def planes(flag,h):
    H=-4*h**3+.75*h**4
    return (1.,h,flag*2*H/(4+math.sqrt(16+2*H))),(-1.,-h,-flag*h**3)
N=240
for flag,pot in enumerate([src['phi'],src['potential']]):
    F=[pot.der(j) for j in range(3)]
    fs=list(map(numeric,F))
    derivatives=[numeric(p.der(j)) for p in F for j in (1,2)]
    residual=0.
    terminal=0.
    slopes=[]
    for h in (-.01,-.001,.001,.01):
        pair=planes(flag,h)
        for sign in (0,1):
            L,R=pair[sign],pair[1-sign]
            F0=evals(fs,L)
            p,q,s=0.,0.,L[0]
            for j in range(1,N+1):
                dx=-L[0]*2*j/N
                x=L[0]+dx
                for _ in range(10):
                    U=(x,L[1]+dx*p,L[2]+dx*q)
                    Z=[1.,p,q]
                    r=[(b-a)/dx-s*c for a,b,c in zip(F0,evals(fs,U),Z)]
                    if max(map(abs,r))<1.e-12:break
                    D=evals(derivatives,U)
                    jac=[[D[2*i]-s*(i==1),D[2*i+1]-s*(i==2),-Z[i]] for i in range(3)]
                    dp,dq,ds=solve(jac,r)
                    p-=dp
                    q-=dq
                    s-=ds
                else:raise AssertionError("Newton convergence")
                residual=max(residual,max(map(abs,r)))
                slopes.append((s-(old if j>1 else L[0]))/(-2*L[0]/N))
                old=s
            terminal=max(terminal,abs(s),max(abs(a-b) for a,b in zip(U,R)))
    assert min(slopes)>.25 and max(slopes)<2/3 and terminal<1.e-10
    print('curved',flag,'arc steps',len(slopes),'slope range %.7f to %.7f'%(min(slopes),max(slopes)))
    print('divided residual < 1e-12, endpoint error < 1e-10')
print('Sampled arcs are not a uniform amplitude certificate. The proof uses compactness.')
