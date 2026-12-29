"""Certificate finder for the two finite lemmas. Only integer arithmetic."""
import sys
from pathlib import Path
from itertools import product
from collections import Counter
import json
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent))
from cone import partitions,spectrum,dot
from diameter import init,fastcut,forms
from levels import TESTS,subdomain
if not __debug__:raise RuntimeError('Run without -O')
TESTS=TESTS+[(2,1,1),(6,3,2),(5,2,1),(4,4,1),(11,4,3),(7,4,1)]
# 200 times theta. Negative selects the linear alternative.
angles=(-1,20,40,60,80,100,110,112,114,116,118,120,122,124,126,128,
        130,135,140,145,150,155,160,170,180,190)
modes=('base','half','quarter','bias')
positions=range(3)

def add(*terms):
    return tuple(sum(c*x[i] for c,x in terms) for i in range(9))
def cuts(P,r):
    J=[tuple(int(j<=k) for k in range(9)) for j in range(9)]
    D=forms(P)
    Q=[add((1,J[a]),(-1,J[c])) for a,b,c in P]
    F=[add((1,J[a]),(-2,J[b]),(1,J[c])) for a,b,c in P]
    # d and e are the positive and negative coefficients on the gap and sum.
    mix=F+[add((d,Q[r]),(-e,D[r])) for d,e in
           [(5,2),(3,1),(15,8),(2,1),(5,3),(30,19)]]
    cross=[add((1,D[r]),(-2,Q[0])),F[0]]
    a,b,c=P[0]
    for u,v in [(a,b),(b,c)]:
        for j in [1,2]:
            cross.append(add((12,Q[0]),(-3,J[u]),(3,J[v]),(-4,D[j]),(-2,D[3-j])))
    return mix,cross

def info(x,P):
    p=spectrum(x)
    d=[];f=[];g=[]
    for i,j,k in P:
        a,b,c=p[i],p[j],p[k]
        z=2*(a+b+c)
        d.append(z)
        f.append(16*(a*a+b*b+c*c-a*b-a*c-b*c))
        g.append((3*(a-c),6*a-z,z-6*c))   # q,k,l in units of 6
    return d,f,g

def prepare(data,r,mode):
    # Uniform scale 24 for all quantities of degree one.
    # In bias mode absorb the two losses 1/(1-eta) into the demands.
    vals=[]
    m={'base':0,'quarter':1,'half':2,'bias':0}[mode]
    beta=mode=='bias'
    mult=(4-m,8 if beta else 4,8 if beta else 4)
    u,v=(r+1)%3,(r+2)%3
    for d,f,g in data:
        t=m*g[0][2]
        h=[4*b-t for b in d]
        D=h[r]; N=min(h[u],h[v])
        if D<=0:return
        DN=D*N
        G=[];E=[]
        for i in positions:
            j,k=(i+1)%3,(i+2)%3
            fac=mult[i]
            f2=f[i]*fac**2
            if mode=='base':
                if i!=0 and f2>h[j]*h[k]:return
            elif i==0:
                if beta:
                    if 36*f2>49*h[j]*h[k]:return
                elif f2>h[j]*h[k]:return
            elif f2>min(h[i]**2,h[j]*h[k]):return
            q,a,b=(c*fac for c in g[i])
            G.append((q,a,b))
            E.append((5*a+6*b)**2 if mode=='base' and i==r else 120*q*q)
        vals.append((D,N,DN,G,E,49*h[1]*h[2] if beta else None))
    return vals

def test(vals,r,choices):
    u,v=(r+1)%3,(r+2)%3
    ok=list(angles)
    for D,N,DN,G,E,bias in vals:
        g0=G[0][choices[0]]
        if bias is not None and 64*g0*g0>bias:return
        x,y,z=G[r][choices[r]],G[u][choices[u]],G[v][choices[v]]
        # All owners different. PSD after diagonal normalization.
        if N*x*x+D*(y*y+z*z)+2*x*y*z>N*D*D:return
        # Two from i!=r. j can be either other block.
        A=120*DN
        for i,b in ((u,z),(v,y)):
            rem=A-E[i]
            if rem<120*N*x or rem*rem<120*A*b*b:return
        # Two from r. Use the same theta for both possible singleton owners.
        B=max(y,z)
        new=[]
        for n in ok:
            if n<0:
                if E[r]+120*B*D<=120*D*D:new.append(n)
            elif (40000*120*D*B*B+400*(200-n)*E[r]*N
                   <=(40000-n*n)*120*D*DN):new.append(n)
        if not new:return
        ok=new
    return ok[0]

def solve(V,P,r,which):
    data=[info(x,P) for x,b in V]
    if which and all(f[0]<=d[1]*d[2] for d,f,g in data):return ['plain']
    for mode in (modes[1:] if which else modes[:1]):
        vals=prepare(data,r,mode)
        if vals is None:continue
        for choices in product(positions,repeat=3):
            n=test(vals,r,choices)
            if n is not None:return [mode,*choices,n]

def children(V,form,bit):
    signs=[dot(x,form) for x,m in V]
    if min(signs)>=0 or max(signs)<=0:return
    return fastcut(V,form,bit),fastcut(V,tuple(-a for a in form),bit)

def tree(V,P,r,which,C,j,counter):
    sol=solve(V,P,r,which)
    if sol is not None:
        counter[sol[0]]+=1
        counter['vertices']+=len(V)
        return sol
    while j<len(C):
        parts=children(V,C[j],1<<(50+j))
        j+=1
        if parts:
            return [j-1]+[tree(W,P,r,which,C,j,counter) for W in parts]
    raise AssertionError((P,r,which,len(V)))

def main():
    V=init(TESTS)
    assert len(TESTS)==18
    counts=[Counter(),Counter()]
    packet=[]
    for P in partitions():
        for r in positions:
            W=subdomain(V,P,r)
            if not W:continue
            cert=[tree(W,P,r,i,rows,0,counts[i]) for i,rows in enumerate(cuts(P,r))]
            packet.append([P,r,*cert])
    print('Initial rays',len(V),'nonempty domains',len(packet))
    for c in counts:print(dict(c))
    (folder/'generated.json').write_text(json.dumps(packet,separators=(',',':'))+'\n')
if __name__=='__main__':main()
