"""Separate rational check of the geometry. No polynomial packing or fitted moments."""
from fractions import Fraction as Q
from itertools import combinations
from math import factorial as fac
def hull(points):
 def half(seq):
  a=[]
  for x,y in seq:
   while len(a)>1:
    i,j=a[-2]; k,l=a[-1]
    if (k-i)*(y-j)>(l-j)*(x-i):break
    a.pop()
   a.append((x,y))
  return a[:-1]
 t=sorted(set(points))
 return half(t)+half(t[::-1])
def area(p):
 return sum(x*v-u*y for (x,y),(u,v) in zip(p,p[1:]+p[:1]))/2
def moments(D,f):
 # Integrate a polynomial of degree <=3 by the four-node triangle rule.
 s=Q(0)
 for i in range(1,len(D)-1):
  T=[D[0],D[i],D[i+1]]
  a,b=map(sum,zip(*T))
  s+=area(T)*(-27*f(a/3,b/3)+25*sum(f((a+2*x)/5,(b+2*y)/5) for x,y in T))/48
 return s
def check(P,d):
 D=hull([(Q(x),Q(y)) for x,y in P])
 A=area(D)
 assert A>0 and moments(D,lambda x,y:1)==A
 h=lambda x:d+x
 M=moments(D,lambda x,y:h(x))
 def E(k,l):
  return moments(D,lambda x,y:h(x)*x**k*y**l)/M
 xx=E(2,0)-E(1,0)**2
 yy=E(0,2)-E(0,1)**2
 xy=E(1,1)-E(1,0)*E(0,1)
 V=xx-xy**2/yy
 S=moments(D,lambda x,y:h(x)**3)/(12*M)
 assert 0<V<=xx and S>0
 vertices=[(x,y,sign*h(x)/2) for x,y in D for sign in [-1,1]]
 def projection(w):
  return area(hull([(y,z-w*x) for x,y,z in vertices]))
 H=projection(0)-A/2
 opt=S*A/(V*H)
 values=[Q(1)]
 for w in [0,Q(1,8),Q(1,2),Q(4,5),1,10,opt,-opt,-2]:
  b=projection(w)
  assert b==H+A*max(Q(1,2),abs(w))
  values.append((b/A)**2/(S/V+w*w))
 return max(values)/min(values)
if __name__=='__main__':
 assert __debug__
 TRI=[(-1,Q(1,2)),(0,0),(0,1)]
 s=Q(93,100)
 r=check(TRI,1/(1-s))
 assert r==(3*s**4+20*s**3+62*s**2+92*s+43)/(2*(s+2)*(s**3+2*s**2+3*s+4))
 e=Q(1,10000)
 cut=TRI[1:]+[(-1+e,(1+e)/2),(-1+e,(1-e)/2)]
 rc=check(cut,1/(1-s))
 assert Q(11,3)<rc<r
 print("Squared ratios, triangle and cut",r,rc)
 count=0
 for a,b in combinations([Q(i,10) for i in range(11)],2):
  for X in (Q(0),Q(1,6),Q(1),Q(9)):
   D=TRI[1:]+[(-1,a),(-1,b),(X,b),(X/2,a)]
   for d in (1,Q(11,10),2,9,40,100):
    assert check(D,d)<Q(366978,100000)
    count+=1
 print("Direct rational polygon projection tests",count)

# Recompute the two quartic sign tables by scalar evaluations and interpolation.
# Direct averaging over the 12 assignments replaces the matching calculation.
from itertools import product, combinations_with_replacement, permutations
from math import comb
def lagrange(n):
 # rows of n! times the inverse Vandermonde on 0,1,...,n
 rows=[]
 for i in range(n+1):
  a=[(-1)**(n-i)*comb(n,i)]
  for j in range(n+1):
   if j==i:continue
   a=[v-j*w for v,w in zip([0]+a,a+[0])]
  rows.append(a)
 return list(zip(*rows))
def moments_control(L,R,u,X):
 def kth(k,j):
  # falling factorial moment for a sample without replacement
  v=1
  s=1
  for i in range(k+1):
   v*=Q(j-i,4-i)
   s+=v
  return 720*s/((k+1)*(k+2))
 def M(n):
  return int((-1)**n*kth(n,L)+X**(n+1)*kth(n,R))
 def val(r,k):
  return sum(comb(k,i)*(u+1)**(k-i)*M(r+i) for i in range(k+1))
 A=M(0)
 H=int(1440*(u+1)+X*kth(0,R)-kth(0,L))
 return A,H,H+A,val(0,1),val(1,1),val(2,1),val(0,3)
def inspect():
 grid=[[moments_control(i,j,t,X) for i,j in product(range(5),repeat=2)]
       for X in range(9) for t in range(5)]
 ix=lagrange(8)
 it=lagrange(4)
 def extract(arr):
  c=[[sum(row[t]*arr[5*x+t] for t in range(5)) for row in it] for x in range(9)]
  return [[sum(row[x]*c[x][t] for x in range(9)) for t in range(5)] for row in ix]
 count=0
 cases=0
 for keys in combinations_with_replacement(range(25),4):
  m=[k//5 for k in keys]
  # Sum over ordered placements of w and z, or w and y.
  slots=[]
  for i,j in permutations(range(4),2):
   a,b=[k for k in range(4) if k!=i and k!=j]
   slots.append(tuple(keys[k] for k in (a,b,i,j)))
  first=[]
  second=[]
  for v in grid:
   r=s=0
   for a,b,i,j in slots:
    L=v[a][0]*v[b][0]*v[i][3]*v[j][6]
    U=300000*(v[i][3]*v[j][5]-v[i][4]*v[j][4])
    r+=266978*L-v[a][1]*v[b][1]*U
    s+=366978*L-v[a][2]*v[b][2]*U
   first.append(r)
   second.append(s)
  R=extract(first)
  S=extract(second)
  if m in ([0,0,0,0],[0,0,0,4]):
   assert R[0][3]<0
   R[0]=[0]*5
  assert min(map(min,R))>=0
  if S[6][2]<0:
   assert 4*S[5][3]*S[7][1]>=S[6][2]**2
   S[6][2]=0
   cases+=1
  assert min(map(min,S))>=0
  count+=1
 assert count==20475 and cases==245
 print("Second reconstruction by integer interpolation, multisets and paired terms",count,cases)
if __name__=='__main__':inspect()
