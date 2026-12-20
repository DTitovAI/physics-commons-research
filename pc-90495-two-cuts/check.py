"""Integer upper sums for the two cuts, followed by the small-cell renewal check.
The renewal portion is adapted from our earlier #4344 (same coefficients).
No external packages.
"""
assert __debug__
assert 75**3 * 10**10 < 73**3 * 104138**2

def box(a,b,U,T,slack,extra,n,k=4):
    D=10**9
    assert D%n==0 and n%1000==0 and 0<=a<=b<=U
    step=D//n
    # rational a,b are billionths
    count=n+extra*n//1000
    z=range(1,count+1)
    W=[j*step for j in z]
    mul=3*T*T
    den=2*n*n*D*10**8
    for rep in range(k):
        F=[];u=v=L=R=0
        # L, R have weights 1,3,5,... counting backwards.
        for i,p in enumerate(W):
            assert p>=0
            x=(p+b)**2
            y=p*p
            L+=2*u+x
            R+=2*v+y
            u+=x;v+=y
            fin=U+(min(mul*L-den*a,mul*R)+den-1)//den
            if rep<k-1: fin=min(fin,(i+1)*step)
            F.append(fin)
        W=F
    # Include closed time cells whose right end can reach 1-h.
    lo=max(0,(D-b)//step-1)
    return max(F[i]-i*step+slack for i in range(lo,count))
def suite(name,lo,hi,U,T,slack,extra):
    hits={}
    def go(a,b,dep=0):
        n=1000*(2**dep)
        r=box(a,b,U,T,slack,extra,n)
        if r<0:
            hits[n]=hits.get(n,0)+1
            return
        if dep>=4:
            raise AssertionError((name,a,b,dep,r))
        mid=(a+b)//2
        go(a,mid,dep+1)
        go(mid,b,dep+1)
    for i in range(lo,hi):go(i*10**6,(i+1)*10**6)
    print(name,hits,flush=True)

suite('all',0,730,730000000,10000,0,0)
suite('large',660,750,750000000,10003,6250000,1)
suite('middle',50,660,750000000,9503,6250000,1)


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


assert emax<=F('.0003') and nmax+F('.001')==F('.00625')
assert F('.001')+F(1,20)*H**2*F('2.501') < 1
print('PASS')
