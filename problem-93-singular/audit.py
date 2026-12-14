"""Second certificate. Standalone exact arithmetic, including all tight sets."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,lcm
if not __debug__:
    raise RuntimeError("Enable assertions")
T=[(x,y,3-x-y) for x in range(4) for y in range(4-x)]
def direct():
    cuts=[([int(t[j]==3) for t in T],F(2,9)) for j in range(3)]
    cuts.extend([([t[j]*(t[j]-1) for t in T],F(4,3)) for j in range(3)])
    V=set()
    for n in range(3,10):
        for c in combinations(range(6),n-3):
            for idx in combinations(range(10),n):
                arr=[[T[j][i] for j in idx]+[9] for i in range(3)]
                arr.extend([[cuts[i][0][j] for j in idx]+[int(9*cuts[i][1])] for i in c])
                for j in range(n):
                    i=next((k for k in range(j,n) if arr[k][j]),None)
                    if i is None:break
                    arr[j],arr[i]=arr[i],arr[j]
                    for a in range(n):
                        if a!=j and arr[a][j]:
                            arr[a]=[r*arr[j][j]-s*arr[a][j] for r,s in zip(arr[a],arr[j])]
                else:
                    if any(row[-1]*row[i]<0 for i,row in enumerate(arr)):continue
                    p=[F(0)]*10
                    for i,j in enumerate(idx):p[j]=F(arr[i][-1],9*arr[i][i])
                    if all(sum(x*y for x,y in zip(p,h)) <= b for h,b in cuts):
                        V.add(tuple(p))
    return V
A=direct()
print('active constraint sets',comb(16,7),'vertices',len(A))
assert len(A)==78
# Independent sign test by direct substitution of positive variables in inverse trace inequality.
def prod(p,q):
 z={}
 for (a,b),c in p.items():
  for (e,f),g in q.items():z[a+e,b+f]=z.get((a+e,b+f),0)+c*g
 return z
def power(q,d):
 p={(0,0):1}
 for i in range(d):p=prod(p,q)
 return p
def plus(p,q,r=1):
 z=p.copy()
 for e,u in q.items():z[e]=z.get(e,0)+u*r
 return z
# a=(m+(m+1)u)/(8+8u), b=a*(j+(j+1)v)/(8+8v)
# Homogenize the terms using 5 factors from a,4 from b/a.
def linear(l,k):return {(0,0):l,(1,0):k}
def tab(m,j):
 ax,dx=linear(m,m+1),linear(8,8)
 ay,dy={(0,0):j,(0,1):j+1},{(0,0):8,(0,1):8}
 f=plus(dx,ax,-1)
 g=plus(prod(dx,dy),prod(ax,ay),-1)
 target=prod(prod(plus(prod(f,dy),g),power(dx,4)),power(dy,3))
 W=[prod(prod(prod(prod(prod(f,g),power(ax,h+l)),power(dx,i)),power(ay,l)),power(dy,3-l)) for i,h,l in T]
 return target,W
scale=lcm(*(x.denominator for z in A for x in z))*8
blocks=0
for i in range(8):
 for j in range(8):
  q=F(1,3) if i<3 else F(1,7)
  target,W=tab(i,j)
  for p in A:
   pp=[int((scale*x)/(1+q if k==9 else 1)) for k,x in enumerate(p)]
   assert all(F(x,scale)==p[k]/(1+q if k==9 else 1) for k,x in enumerate(pp))
   ratio=10*(1+F(12,25)*q)
   for d in range(6):
    for e in range(5):
     assert target.get((d,e),0)*scale*ratio.denominator>=ratio.numerator*sum(h*r.get((d,e),0) for h,r in zip(pp,W)),(i,j,p)
   blocks+=1
print('independent positive substitution boxes',blocks,'coefficients',30*blocks)
