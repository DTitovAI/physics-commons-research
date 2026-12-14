"""Certified centre residual in physical coordinates. Requires python-flint."""
from flint import arb as A, ctx
from pathlib import Path
ctx.prec=138
pi=A.pi()
def polar(t,r):
 s,c=t.sin_cos()
 return (r*c,r*s)
def load():
 global d,h,w,n,verts,edges,L
 d,h,w=[A(0)],[A(0)],[A(0)]
 for row in Path('center.txt').read_text().splitlines():
  t,z,e=map(A,row.split())
  d.append(t*pi);h.append(z);w.append(e)
 n=len(d)-1
 assert d[-1].overlaps(pi) and Path('center.txt').read_text().splitlines()[-1].startswith('1 ')
 verts=[]
 for sector in range(3):
  for j in range(2*n):
   k=j if j<=n else 2*n-j
   x=2*pi*sector+(d[k] if j<=n else 2*pi-d[k])
   verts.append(polar(x/3,(-h[k]/3).exp()))
 edges=[];L=[]
 for i,((x,y),(s,t)) in enumerate(zip(verts,verts[1:]+verts[:1])):
  dx=s-x;dy=t-y;l2=dx*dx+dy*dy;l=l2.sqrt()
  cross=x*dy-y*dx
  assert l>0 and cross>0
  if i<n:
   assert h[i+1]>h[i]
   assert d[i+1]>d[i] and h[i+1]<A('1.66')
   assert h[i+1]>w[i+1]
   assert w[i+1]<A('.02') and w[i+1]>A('.001')*d[i+1] and w[i+1]<A('.08')*d[i+1]
   dx0=d[i+1]-d[i]
   assert dx0<A('.038') and h[i+1]+w[i+1]<A('1.11')*d[i+1]
   bound=(1+((h[i+1]-h[i])/dx0+dx0)**2)/3
   tol=min(w[i],w[i+1]) if i else w[i+1]/4
   assert bound*dx0**2/8 < A('.007')*tol
   assert (d[i+1]-d[i])**2/2<w[i+1]
   for a,b in ((x,y),(s,t)):
    assert abs(a*dx+b*dy)<A('1.2')*cross
    assert a*a+b*b-l2/4>A('.56')**2
   assert l<A('.025')
   L.append(l)
  edges.append((x,y,dx,dy,1/l2,l.log()-1))
 _,_,u,v,_,_=edges[0]
 assert abs((u*u-v*v)/(u*u+v*v))<A('.037')
 assert A('.693')<v/L[0]<A('.700') and u<0
 assert L[0]/d[1]<A('.482')
def potential(x,y,idx=-1,side=-1):
 logs=[]
 for i,(a,b) in enumerate(verts):
  if i==idx:logs.append(None)
  else:logs.append(((a-x)*(a-x)+(b-y)*(b-y)).log()/2)
 logs.append(logs[0])
 f=A(0);p=A(0)
 for i,(a,b,u,v,inv,lg) in enumerate(edges):
  # Integral of log distance along edge, divided by length.
  C=(a-x)*v-(b-y)*u
  if i==idx or i+1==idx or (idx==0 and i==len(edges)-1):
   I=lg;C=A(0)
  elif side==i:
   # The supporting line contains the point. Its potential contribution is zero.
   continue
  else:
   dot=(a-x)*u+(b-y)*v
   angle=A.atan2(C,(a-x)*(a-x)+(b-y)*(b-y)+dot)
   assert angle.is_finite() and angle.rad()<A('1e-15'),(idx,i,angle,C,(a-x)*(a-x)+(b-y)*(b-y)+dot)
   I=logs[i+1]+dot*inv*(logs[i+1]-logs[i])+C*inv*angle-1
  f+=C*I
  if idx==0:p-=v*I
 return f,p
def start():
 global base,omega,scale
 load()
 base,omega=potential(*verts[0],0)
 print('tip radial derivative',omega,flush=True)
 assert 0<omega<4
 scale=9*A('.5')
def point(i,t):
 x,y,u,v,_,_=edges[i]
 x+=t*u;y+=t*v
 return x,y
def value(i,t,idx=-1):
 x,y=verts[idx] if idx>=0 else point(i,t)
 v,p=potential(x,y,idx,i)
 return scale*(v-base-omega*(x*x+y*y-1))
def param():
 r=d[1]/(3*1024)
 _,_,u,v,_,_=edges[0]
 z=r.tan()
 return z/(v-z*u)

def depth_test():
 # Lower bound, uniform in the evaluation angle and all z >= 1.63.
 # The first angular piece is handled by 2 log(y/2)-2.
 b=d[1]*(2*(d[1]/2).log()-4)
 for i in range(1,n):
  y0,y1=d[i],d[i+1]
  s0=h[i]-max(w[i],w[i+1])
  s1=h[i+1]+max(w[i],w[i+1])+(y1-y0)**2/8
  assert s0>0 and s1<2
  t=(2*(s0.cosh()-y0.cos())).log()+s0-2*(1+(s1-A('1.63')).exp()).log()
  assert t<0 or t>0
  b+=(y1-y0)*t*((-A(2)*(s0 if t<0 else s1))/3).exp()
 print("higher-root test",b)
 assert b>A('.04')
def certify():
 assert __debug__
 start()
 depth_test()
 assert n==454
 gaps={}
 for ln in Path('gaps.txt').read_text().splitlines():
  i,k=map(int,ln.split())
  assert i not in gaps and k>10000
  gaps[i]=A(k)/10**9
 assert set(gaps)==set(range(n))
 assert gaps[0]<A('.486') and all(gaps[j]<A('.101') for j in range(1,16))
 # Normalized physical potential F. Interpolate between calculated points
 # along a straight segment and divide the error by a lower angular bound.
 f=[None]+[value(i-1,A(1),i) for i in range(1,n+1)]
 ts=param()
 assert A('.00097')<ts<A('.00098')
 assert (ts*L[0])/(d[1]/1024)<A('.482')
 count=0
 worst=0
 def certify_piece(i,t,s,r0,r1,depth):
  nonlocal worst,count
  assert depth<=22 and s>t
  if i==0:
   x,y=point(i,t)
   angle=A.atan2(y,x)*3
  else:angle=d[i]
  l=L[i]*(s-t)
  err=9*l*l*(12+2*(10/l).log())/8
  budget=gaps[i]*angle**2
  if err+abs(r0)<budget and err+abs(r1)<budget:
   count+=1
   worst=max(worst,float((abs(r0)/budget).upper()),float((abs(r1)/budget).upper()))
   return
  m=(t+s)/2
  v=value(i,m)
  certify_piece(i,t,m,r0,v,depth+1)
  certify_piece(i,m,s,v,r1,depth+1)
 r0=value(0,ts)
 assert abs(r0)<A('.26')*(d[1]/1024)**2
 for i in range(n):
  certify_piece(i,A(0) if i else ts,A(1),f[i] if i else r0,f[i+1],0)
  if i%100==0:print("through edge",i,"subedges",count,flush=True)
 print("All",n,"edges passed on",count,"subedges. Endpoint fraction (diagnostic)",round(worst,6))
 print("First cutoff residual / angle squared",r0/(d[1]/1024)**2)
 print("Max depth bracket",h[-1]-w[-1],h[-1]+w[-1])
 assert A('1.6346')<h[-1]-w[-1] and h[-1]+w[-1]<A('1.6716')
if __name__=='__main__':
 if not __debug__: raise RuntimeError('Enable assertions')
 certify()
