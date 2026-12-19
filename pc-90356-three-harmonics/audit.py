"""Optional second evaluation of every final box with python-flint 0.8.0."""
from functools import lru_cache
from flint import arb,ctx
import check as C
import subprocess,tempfile,os
from pathlib import Path
ctx.prec=144
M=32768
P=4*M
@lru_cache(None)
def cos(i):
    return (arb(i)/(2*M)).cos_pi()
def pair(x,y=None):
    if y is None:y=x
    corners=[cos(x),cos(y)]
    for j in range((x+M-1)//M,y//M+1):
        corners.append(cos(j*M))
    return min(t.lower() for t in corners),max(t.upper() for t in corners)
def lo(a,i,j):return a*(i if a>=0 else j)
def hi(a,i,j):return a*(j if a>=0 else i)
@lru_cache(None)
def slabs(f,g,h):
    cuts=[arb(1)+arb(i)/96 for i in range(97)]
    def V(u):return (3*u*u-4)*f/(3*u**f)
    def b(u):return f*u**(g-f)/g
    def c(u):return f*u**(h-f)/h
    seq=[]
    for i,(x,y) in enumerate(zip(cuts,cuts[1:])):
        u=4*f*96**2
        if (96+i)**2*3*(f-2)<=u<=(97+i)**2*3*(f-2):
            top=V((arb(4*f)/(3*(f-2))).sqrt())
        else:top=max(V(x).upper(),V(y).upper())
        seq.append((b(x),b(y),c(x),c(y),top))
    return seq
def leaf(row):
    f,g,h,r,kind,a,b,c,d,t,u,s,v=map(int,row.split())
    from math import gcd
    mul=gcd(f,g,h)
    f1,g1,h1=f//mul,g//mul,h//mul
    X=pair(f1*r)
    Y=pair(g1*r+a,g1*r+b)
    Z=pair(h1*r+c,h1*r+d)
    A,R,D,E=pair(t,u),pair(M-u,M-t),pair(s,v),pair(M-v,M-s)
    B=R[0]*D[0],R[1]*D[1]
    U=R[0]*E[0],R[1]*E[1]
    if kind==1:
        q=arb(0)
        scales=(A,D,E) if f==3 else (A,B,U)
        for j,cs,amp in zip((f,g,h),(X,Y,Z),scales):
            q+=hi(cs[1],*amp)*(j-3)/j
            assert q<=0
        ac=pair((h1-f1)*r+c,(h1-f1)*r+d)[0]
        ab=pair((g1-f1)*r+a,(g1-f1)*r+b)[0]
        bc=pair((h1-g1)*r+c-b,(h1-g1)*r+d-a)[0]
        assert (lo(ab,A[0]*D[0],A[1]*D[1])+lo(ac,A[0]*E[0],A[1]*E[1])
               +lo(bc,B[0]*E[0],B[1]*E[1])>=0)
    else:
        x,y,z=lo(X[0],*A),lo(Y[0],*B),lo(Z[0],*U)
        for l,w,i,j,bound in slabs(f,g,h):
            assert x+lo(y,l,w)+lo(z,i,j)>bound
if __name__=='__main__':
    tasks=C.jobs()
    src=Path('boxes.cpp').read_text()
    for kind,label in enumerate(('inner','outer'),1):
        key=label+'++;return true;'
        assert src.count(key)==1
        emit='cerr<<f<<" "<<g<<" "<<h<<" "<<r<<" '+str(kind)+'";'
        emit+=' for(auto e:q)cerr<<" "<<e.a<<" "<<e.b; cerr<<"\\n";'
        src=src.replace(key,emit+key)
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)
        (p/'test.cpp').write_text(src)
        C.feed(p/'in',tasks)
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2',str(p/'test.cpp'),'-o',str(p/'run')],check=True)
        with (p/'in').open() as inp:
            result=subprocess.run([str(p/'run')],stdin=inp,capture_output=True,text=True,check=True)
    rows=result.stderr.splitlines()
    assert len(rows)==7151
    for item in rows:
        try:leaf(item)
        except Exception:
            print('verify',item)
            raise
    print('Second pass at',ctx.prec,'bits:',len(rows),'leaves checked')
