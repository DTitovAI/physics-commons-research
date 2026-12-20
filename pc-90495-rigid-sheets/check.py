"""Rational certificate for the reserve in the rigid-sheet theorem."""
from fractions import Fraction as F
from hashlib import sha256

H,C,L,D,M=map(F,('0.05','1.53','1.08','0.92','1.03'))
assert C>=F(3,2)+H/2+H*H/16
assert C*(H/2)**2 < F(1,1000)
assert 0<1-C*H and 1+C*H<=L
nmax=H*H*(F('2.05')+H)
emax=H*H*(F('0.5')+H)/10
assert 1-H/2-H-nmax/2>=D and 1+H/2+F(1,1000)<=M
assert (1+emax)*M**3<F('1.1')
def K(A,r):
    return 6*r*max(0,A-r)
delta=F(1,100)
scale=10**6
cells=205
def budget(i):
    a=i*delta
    b=a+delta
    # Minimum of s/L on a cell with the linear clock cost removed.
    loss=a/L if b<=1-F(3,2)*H else 0
    if b<=F(1,2):
        clock=F('0.11')*a
    else:
        clock=F('0.11')*max(0,F(1,2)-max(0,a-M))
    lo=max(0,a-1)
    hi=max(0,b-1+H)
    peak=min(hi,max(lo,M/2))
    charge=C*K(M,peak)/12
    return loss-clock-charge
def weight(j):
    return delta*min(K(D,(j-1)*delta),K(D,(j+1)*delta))
weights=[None]+[weight(j) for j in range(1,cells)]
n=[]
for i in range(cells):
    bound=budget(i)+sum(weights[i-j]*n[j] for j in range(i))
    assert bound>=0,(i,bound)
    n.append(F(min(scale,int(bound*scale)),scale))
assert n[0]==0 and min(n[1:])>0 and max(n)<=1
# Outside these cells the source costs vanish and the input reserve is nonnegative.
assert cells*delta>=1+M and cells*delta>=F(1,2)+M
print('Certified cells:',cells)
print('Strictly positive after the first:',min(n[1:]),'through',max(n[1:]))
print('SHA-256 of integer coefficients, comma separated:',
      sha256(','.join(str(int(v*scale)) for v in n).encode('ascii')).hexdigest())
print('Rational reserve check passed.')

# Unrestricted case. Verify both cuts by rational rectangle covering.
H,A,L,l,u=map(F,('0.693','0.029','0.47','0.727','0.8'))
assert (F(3,4)/H)**3 < F('1.12588')**2
assert l+L>1 and u+A<2*L and H<l and u-l<L
def checkrectangle(a,b,p,q,pulsed,own,depth=0):
    # h in [a,b], s in [p,q]. A zero-pulse test at boundary points
    # is allowed even when the own pulse has contributed in the past.
    if q+b<1:
        return (0,depth)
    previous=1 if a+L>u+A else 2
    k=max(0,A-max(0,a-A)**4/4)
    def bump(x):
        ownpart=6*min(u-l,max(0,q-l))*max(0,q-l)*(l+x+A) if own else 0
        return A*(F(3,2)*previous*(u-l)*(q+x+A)**2+ownpart)
    f=H-p+p**4/4
    right=f+bump(0)
    threshold=A if pulsed else 0
    if right<threshold:
        return (1,depth)
    v=q**3+F(3,2)*b*q*q-1
    left=f+max(a*v,b*v)+bump(b)+3*(q+k)*(b+A)**2*k
    if left<threshold:
        return (1,depth)
    assert depth<30,(a,b,p,q)
    if q-p>=b-a:
        m=(p+q)/2
        parts=[(a,b,p,m),(a,b,m,q)]
    else:
        m=(a+b)/2
        parts=[(a,m,p,q),(m,b,p,q)]
    sub=[checkrectangle(*box,pulsed,own,depth+1) for box in parts]
    return sum(r[0] for r in sub),max(r[1] for r in sub)
for name,box in (
    ('small',(0,L,1-H,F(1),False,False)),
    ('before',(L,H,1-H,l,False,True)),
    ('inside',(L,H,l,u,True,True)),
    ('after',(L,H,u,F(1),False,True))):
    print(name,'rectangles and maximum depth',checkrectangle(*box))
print('All unrestricted checks passed.')
