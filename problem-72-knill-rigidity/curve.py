"""Independent high-precision diagnostic of (9). Requires mpmath 1.3.0."""
from itertools import permutations, combinations_with_replacement
from mpmath import mp as m
if not __debug__:
    raise SystemExit("Enable assertions")
m.dps=85
I=m.eye(2)
J=m.matrix([[0,1],[1,0]])
S=m.matrix([[0,1],[-1,0]])
t=m.sqrt(2)
x=m.mpf(1)/3
d=m.sqrt(2*x/9)
D=m.sqrt((x+d)/2)*I+m.sqrt((x-d)/2)*S
A=(-I+t*S)/3
B=(t*I-2*S)/3
N=t*D

def block(a,b,c,d):
    g=m.zeros(4)
    g[:2,:2]=a
    g[:2,2:]=b
    g[2:,:2]=c
    g[2:,2:]=d
    return g

def per(a):
    return a[0,0]*a[1,1]+a[1,0]*a[0,1]

V=t*I/3-S/12
H=block(I/3,V,V.T,I)
Pj=(5*m.eye(4)/4-H)*6/7
X=block(89*t*S/126,-23*t*I/84+10*S/63,23*t*I/84+10*S/63,-7*t*S/36)
dG=block(A,B,N,D)*(X-Pj)

def diagnostic(s):
    n=N+s*dG[2:,:2]
    w=D+s*dG[2:,2:]
    P=B**-1
    Pl=P-s*P*dG[:2,2:]*P
    Q=J*w.T*J*n/per(w)
    Rg=(Q*J*Q.T-per(n)*J/per(w))/2
    Sg=Pl*J*Pl.T
    M=Rg*Sg**-1
    detroot=m.sqrt(m.det(M))
    C=(M+detroot*I)/m.sqrt(M[0,0]+M[1,1]+2*detroot)
    b=(C*Pl)**-1
    g=block(I-b*Q,b,n,w)
    full=m.eye(6)
    for i,r in enumerate([1,3,4,5]):
        for j,c in enumerate([1,3,4,5]):
            full[r,c]=g[i,j]
    scale=max(1,max(m.svd(g,compute_uv=False)))
    full=full/scale
    loss=6-m.fsum(v*v for v in full)
    amp=per(w)/scale**4
    assert loss>0 and max(m.svd(full,compute_uv=False))<=1+m.mpf("1e-70")
    err=m.mpf(0)
    for i in (0,1):
        for j in (2,3):
            cols=list(permutations([i,j,4,5]))
            for a,b in combinations_with_replacement(range(4),2):
                h=m.fsum(full[a,r]*full[b,q]*full[4,u]*full[5,v] for r,q,u,v in cols)
                y=(amp if (i,j)!=(1,3) else -amp) if (i,j)==(a,b) else 0
                err=max(err,abs(h-y))
    assert err<m.mpf("1e-70")
    return loss,(1-(amp/d)**2)/loss

print("s    total leakage    relative success deficit / leakage")
for k in (3,5,7,10,14):
    s=m.mpf(10)**-k
    loss,r=diagnostic(s)
    assert abs(r-1/m.mpf(12)) < 50*s
    print("1e-"+str(k),m.nstr(loss,14),m.nstr(r,16))
print("Five contractions checked at 85 digits, all 40 amplitude errors below 1e-70 in each")

