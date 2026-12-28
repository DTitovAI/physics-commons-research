"""Diagnostic for the weighted, centered differential."""
import sys,math,random
sys.path.insert(0,'.')
from probe import test
def calc(d,tr=False):
 A=test(d)
 # Jacobi largest eigenvalue
 n=len(d); N=range(n)
 m=[sum(d[i]*A[i][j] for i in N) for j in N]
 B=[[math.sqrt(d[i]/d[j])*(A[i][j]-m[j]) for j in N] for i in N]
 if tr:print('centered rows in mass coordinates',B)
 H=[[(B[i][j]+B[j][i])/2 for j in N] for i in N]
 for _ in range(16):
  for i in N:
   for j in range(i):
    a=H[i][j]
    if abs(a)<1e-9:continue
    z=(H[i][i]-H[j][j])/(2*a)
    t=math.copysign(1,z)/(abs(z)+math.sqrt(1+z*z));c=(1+t*t)**(-.5);s=c*t
    for k in N:
     if k!=i and k!=j:
      h,g=H[i][k],H[j][k]
      H[k][i]=H[i][k]=c*h+s*g; H[k][j]=H[j][k]=-s*h+c*g
    H[i][i]+=t*a;H[j][j]-=t*a;H[i][j]=H[j][i]=0
 return max(H[i][i] for i in N)
random.seed(2026)
for n in [2,3,4,5,7,12]:
 r=0
 for k in range(150):
  v=[10**random.uniform(-6,0) for _ in range(n)];d=[x/sum(v) for x in v]
  a=calc(d)
  if a>r:r=a;arg=d
 print(n,calc([1/n]*n),r,[round(x,6) for x in arg])
