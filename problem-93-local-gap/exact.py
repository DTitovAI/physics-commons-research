"""Exact arithmetic certificate of the finite identities in proof.md. Python >=3.9."""
from fractions import Fraction as Q
from math import lcm, isqrt
from itertools import permutations,combinations,combinations_with_replacement
from functools import lru_cache
import json,sys
from pathlib import Path

# 1,s,r,sr,t,st,rt,srt, with s^2=2,r^2=3,t^2=6+2sr. All positive.
def mul(i,j):
    i0=i&3
    j0=j&3
    f=[1,2,3,6][i0&j0]
    k=i^j
    if i&j&4:
        return [(k,6*f),(k^3,2*f*[1,2,3,6][k])]
    return [(k,f)]
prod=[[mul(i,j) for j in range(8)] for i in range(8)]
class F:
    def __init__(self,z):
        if isinstance(z,F):
            self.a=z.a
        elif isinstance(z,(list,tuple)):
            self.a=tuple(map(Q,z))
        else:
            self.a=(Q(z),)+(Q(0),)*7
    def __add__(self,y):
        return F([a+b for a,b in zip(self.a,F(y).a)])
    __radd__=__add__
    def __neg__(self):
        return F([-a for a in self.a])
    def __sub__(self,y):
        return self+-F(y)
    def __rsub__(self,y):
        return -self+y
    def __mul__(self,y):
        if isinstance(y,(int,Q)):
            return F([c*y for c in self.a])
        v=[Q(0)]*8
        for i,a in enumerate(self.a):
            if a:
                for j,b in enumerate(y.a):
                    if b:
                        for k,h in prod[i][j]:
                            v[k]+=a*b*h
        return F(v)
    __rmul__=__mul__
    def __truediv__(self,y):
        return self*Q(1,y)
    def __eq__(self,y):
        return self.a==F(y).a
    def __repr__(self):
        return '+'.join(str(x)+['','s','r','sr','t','st','rt','srt'][i]
                        for i,x in enumerate(self.a) if x) or '0'
def atom(j):
    return F([int(i==j) for i in range(8)])
one,s,r,t=map(atom,[0,1,2,4])
a,b=(r-s)*t/6,t/6
p=s*r/9
assert a*a+b*b==one/3 and b*b-a*a==p and 2*a*b==r/9 and p*p==Q(2,27)
M=[[-one/3,s/3,-2*one/3,-s/3],[-s/3,-one/3,s/3,-2*one/3],
   [s*b,s*a,a,-b],[s*a,-s*b,-b,-a]]
for i,j in combinations_with_replacement(range(4),2):
    assert sum(row[i]*row[j] for row in M)==int(i==j)
print('orthogonality and p^2=2/27 OK')
@lru_cache(None)
def per(rows,cols):
    if not rows:
        return one
    return sum(M[rows[0]][c]*per(rows[1:],cols[:j]+cols[j+1:]) for j,c in enumerate(cols))
def amp(out,src,direction=None):
    rows=tuple(sorted(out+(2,3)))
    cols=tuple(sorted(src+(2,3)))
    if direction is None:
        return per(rows,cols)
    i,j=direction
    return sum(per(rows,tuple(sorted(cols[:h]+(i,)+cols[h+1:]))) for h,c in enumerate(cols) if c==j)+F(0)
# v = |11>, u = (|20>+|02>)/sqrt(2), w = (|20>-|02>)/sqrt(2).
# In terms of raw creation monomials, u and w use factors 1/2.
vw=[[(1,(0,1))],[(Q(1,2),(0,0)),(Q(1,2),(1,1))],[(Q(1,2),(0,0)),(-Q(1,2),(1,1))]]
def entries(z=None):
    return ([amp((),(),z)]+[amp((i,),(j,),z) for j in range(2) for i in range(2)]+
            [sum(x*y*amp(a,b,z) for x,a in u for y,b in v) for u in vw for v in vw])
assert entries()==[p,p,0,0,p,-p,0,-2*s*p/3,0,-p,0,0,0,p/3]
print('p, pI and full normalized two-photon action OK')
J=[[entries((i,j)) for j in range(4)] for i in range(4)]
# Coefficients of x^2, y^2 and ixy of the complex functional, in input-first single order
h=s/24
weights=[[Q(5,12),Q(1,4),h,-h,Q(1,4),-Q(1,12),0,0,0,0,0,-h,0,0],
         [Q(1,4),Q(1,4),0,0,Q(1,4),0,0,0,0,-Q(1,4),0,0,0,0],
         [0,h,-Q(1,6),-Q(1,6),-h,0,Q(1,12),0,-Q(1,4),0,0,0,h,0]]
for k,(z,l,m,n) in enumerate(zip(weights,[Q(1,3),Q(1,2),0],[-Q(1,12),0,s/4],[-s/3,-s/4,-Q(1,4)])):
    G=[[sum(c*d for c,d in zip(z,col)) for col in row] for row in J]
    if k<2:
        H=[[l,0,m,n],[0,l,-n,m],[m,-n,1,0],[n,m,0,1]]
    else:
        H=[[0,0,m,n],[0,0,n,-m],[-m,-n,0,0],[-n,m,0,0]]
    assert G==[[p*v for v in row] for row in H],(k,G)
print('three normal matrices OK')
K=[[1,s],[-s,1],[1,0],[0,1]]
for z in (None,0,1):
    A=[[sum(amp(o,(i,) if z is None else (i,z))*K[i][j] for i in range(4)) for j in range(2)]
       for o in ([(0,),(1,)] if z is None else [(0,0),(0,1),(1,1)])]
    H={None:[[0,0],[0,0]],0:[[-8*one/3,-4*s/3],[s/3,-8*one/3],[-4*one/3,-2*s/3]],
       1:[[2*s/3,-4*one/3],[-8*one/3,-s/3],[4*s/3,-8*one/3]]}[z]
    assert A==[[p*v for v in row] for row in H],(z,A)
print('idle-to-core elimination identities OK')
def det(A):
    if not A: return one
    return sum((-1)**j*a*det([row[:j]+row[j+1:] for row in A[1:]])
               for j,a in enumerate(A[0]) if a!=0)
for sign in (-1,1):
    C=list((combinations if sign<0 else combinations_with_replacement)(range(4),2))
    # first 5 rows and a real component of the selected two-photon output
    rows=[0,1,2,3,4,5 if sign<0 else 6]
    A=[[(J[i][j][k]+sign*J[j][i][k])/(1+int(i==j)) for i,j in C] for k in rows]
    for size in (5,6):
        for cc in combinations(range(len(C)),size):
            d=det([[row[j] for j in cc] for row in A[:size]])
            if d!=0:
                # Each displayed determinant is a nonzero single rational times 1,s,r or sr.
                assert sum(bool(c) for c in d.a)==1 and not any(d.a[4:])
                print('sign',sign,'rows',rows[:size],'cols',[C[j] for j in cc],'det',d)
                break
        else: raise AssertionError('finite rank check failed')
print('all identities verified')

# Circuit at cos(t_angle)=3/5 and sin(t_angle)=4/5, no approximations.
def encode(g):
    root=t+s
    powers=[one]
    for _ in range(8): powers.append(powers[-1]*root)
    assert powers[8]-32*powers[6]+240*powers[4]-512*powers[2]+64==0
    A=[[v.a[i] for v in powers[:8]]+[F(g).a[i]] for i in range(8)]
    for i in range(8):
        j=next(k for k in range(i,8) if A[k][i])
        A[i],A[j]=A[j],A[i]
        A[i]=[v/A[i][i] for v in A[i]]
        for j in range(8):
            if i!=j:
                A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    z=[row[-1] for row in A]
    assert sum(x*y for x,y in zip(powers,z))==g
    return z
def writecircuit():
    # Single-particle order is restored to the problem's rail order here.
    c,h=Q(3,5),Q(4,5)
    matrix=[[[F(int(i==j)),F(0)] for j in range(7)] for i in range(7)]
    rail=[1,3,4,5]
    for i in range(4):
        for j in range(4):
            u,v=(c if i<2 else 1),(c if j<2 else 1)
            x,y=(h if i<2 else 0),(h if j<2 else 0)
            matrix[rail[i]][rail[j]]=[u*v*M[i][j]+x*y*M[i^1][j^1],x*v*M[i^1][j]-u*y*M[i][j^1]]
    arr=[[[encode(t) for t in z] for z in row] for row in matrix]
    den=lcm(*(a.denominator for row in arr for z in row for comp in z for a in comp))
    arr=[[[[int(a*den) for a in comp] for comp in z] for z in row] for row in arr]
    # Exact interval for t+s, via nested integer square roots.
    bits=128
    D=1<<bits
    lower=isqrt(2*D*D)+isqrt(6*D*D+2*isqrt(6*D**4))
    poly=[64,0,-512,0,240,0,-32,0,1]
    bracket=dict(bits=bits,lower=lower,upper=lower+4)
    pth=Path('test')
    pth.mkdir(exist_ok=True)
    (pth/'circuit.json').write_text(json.dumps(dict(polynomial=poly,interval=bracket,denominator=den,matrix=arr),separators=(',',':'))+'\n')
    print('test/circuit.json written, denominator',den)
if __name__=='__main__' and '--write' in sys.argv:
    writecircuit()
