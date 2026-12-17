"""Exact checks of the constants, seed constraints and first summands."""
from basis import v,r,F,M,check_basis
from series import cuts,sequence,terms,weights,entropy_cut,dot,radius
from itertools import islice
check_basis()
for k in [256,257,2048,256*1024**3]:
 w=weights(k)
 candidate=[F(k+1,2)/k]*2+[F(1)]+[F(0)]*11
 assert sum(candidate)==2+F(1,k)
 assert F(24,k)<=F(1,8) and F(5,3)**3>4
 for a,b in islice(cuts(k),2):assert dot(a,candidate)>=b
 p=F(24,k)
 assert (p/3-F(4,k))/p**2==F(k,144)
 p=F(1,24*k)
 assert p/3-4*k*p**2==F(1,144*k)
 assert F(1,144*k)-4/w[-1]>F(1,288*k)
 assert 1024*k/144>4*k
 h=[3*t+sum(a*s for a,s in zip(w,b)) for t,*b in zip(v,*r)]
 assert h[-1]==12+F(2,k)+30721*k and h[-1]<=30722*k
 matus=[-q+sum(a*b/c for a,b,c in zip(rest,candidate,w)) for q,*rest in zip(*M)]
 assert sum(map(abs,matus))<=5*k
 assert dot(matus,h)==-1+F(1,k)
 assert -dot(matus,h)/(5*k*h[-1])>F(1,160000*k*k)
 print('k',k,'calibration, catalogue distance and disjoint bands OK')
lam=F(1,64)
for j in range(1,120):
 d=lam/2**(j+1)
 t=radius(lam,j)
 assert 14*t*F(8,7)/d==F(1,2**(2*j+1))
assert 1-16*lam==F(3,4)
w=weights(256)
zs=list(islice(sequence(cuts(256)),4))
assert zs[0][0][1]==F(1,72)
assert zs[0][0]!=zs[1][0] and zs[0][0] not in zs[1][1]
row=[-q for q in M[0]]
for i,t in enumerate(islice(terms(),4)):
 row=[x+y for x,y in zip(row,t)]
 assert dot(row,v)==-1
 assert all(dot(row,h)==z/q for h,z,q in zip(r,zs[i][0],w))
 print('series term',i+1,*t)
law=[(0,0,0,0),(1,0,0,1),(1,0,1,0),(1,1,1,1)]
cut,level=entropy_cut(law*512,w)
assert level>F(1,10)
assert dot(cut,zs[-1][0])>level
# A different finite distribution defeats the first two seed cuts taken alone.
cut,level=entropy_cut([(0,0,0,0),(1,0,1,0)]+[(1,0,0,1),(1,1,1,1)]*127,w)
# Replicate the sample to narrow the entropy intervals.
test=([(0,0,0,0),(1,0,1,0)]+[(1,0,0,1),(1,1,1,1)]*127)*128
cut,level=entropy_cut(test,w)
assert dot(cut,zs[-1][0])<level
print('the four-term partial sum fails a later rational law as expected')
