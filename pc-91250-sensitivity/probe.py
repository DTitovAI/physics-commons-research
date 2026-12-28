"""Floating-point diagnostics of the unrestricted log-length Jacobian."""
import math,random
def solve(M,u):
 n=len(u); A=[x[:]+[v] for x,v in zip(M,u)]
 for j in range(n):
  A[j]=[x/A[j][j] for x in A[j]]
  for i in range(n):
   if i!=j:A[i]=[x-A[i][j]*y for x,y in zip(A[i],A[j])]
 return [x[-1] for x in A]
def test(d):
 n=len(d); D=range(n)
 b=[(2*i-n+1)/n for i in D]
 for _ in range(100):
  m=[[1/(x-y) if i!=j else 0 for j,y in enumerate(b)] for i,x in enumerate(b)]
  M=[[-d[j]*x*x for j,x in enumerate(row)] for row in m]
  for i in D:M[i][i]=1-sum(M[i])
  e=[sum(m[i][j]*d[j] for j in D)-b[i] for i in D]
  if max(map(abs,e))<2e-10:break
  s=solve(M,e)
  step=min([1]+[0.7*(b[j]-b[j-1])/(s[j-1]-s[j]) for j in range(1,n) if s[j]<s[j-1]])
  b=[x+step*y for x,y in zip(b,s)]
 else: raise ArithmeticError('pole convergence')
 c=[];al=[]
 for l,r in zip([-3]+b,b+[3]):
  for _ in range(72):
   x=(l+r)*.5
   if x==l or x==r:break
   if x>sum(p/(x-y) for p,y in zip(d,b)):r=x
   else:l=x
  c.append(x);al.append(1/(1+sum(p/(x-y)**2 for p,y in zip(d,b))))
 A=[]
 for i in D:
  u=solve(M,[m[j][i]*d[i] for j in D])
  col=[0]*n
  for x,a in zip(c,al):
   v=a*(d[i]/(x-b[i])+sum(p*t/(x-y)**2 for p,t,y in zip(d,u,b)))
   da=-a*a*(d[i]/(x-b[i])**2-2*sum(p*(v-t)/(x-y)**3 for p,t,y in zip(d,u,b)))
   for j in D:col[j]+=da*math.log(abs(x-b[j]))+a*v/(x-b[j])
  A.append(col)
 assert max(abs(sum(row)-.5) for row in zip(*A))<1e-5
 return list(zip(*A))
if __name__=='__main__':
 random.seed(4240)
 for d in [[.25]*4,[.45,.1,.45],[.98,.01,.01],[.1,.8,.1],[.4,.1,.2,.3]]:
  print('weights',d)
  for r in test(d):print(' '.join('% .5f'%x for x in r))
 for n in (3,4,7,12):
  best=[1,1,0,0]
  for _ in range(120):
   d=[10**random.uniform(-5,0) for _ in range(n)]
   d=[x/sum(d) for x in d];A=test(d)
   best=[min(best[0],min(x/p for row in A for x,p in zip(row,d))),min(best[1],sum(min(r) for r in zip(*A))),max(best[2],max(sum(abs(x-y) for x,y in zip(v,w))/2 for v in A for w in A)),max(best[3],max(A[i][i]-.5*d[i] for i in range(n)))]
  print(n,'min entry per mass, common part, oscillation norm, centered diagonal',*(round(x,5) for x in best))
