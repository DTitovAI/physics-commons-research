"""Rational bounds on all triangle sides. No solver, floating point or tolerance."""
from radial import F, PI0, PI1, small_h, pi_check, lru_cache

# (degree: constant, linear and mixed coefficient), units 1/10^6.
M={0:(9236670,0,0),
   1:(11625112,1614536,1167291),
   2:(365899,548847,823272),
   3:(8690508,-1502277,375570),
   4:(23576539,-2883895,720975),
   5:(19336558,-863956,215990),
   8:(13307662,1059633,264909),
   9:(13667422,4044149,1324685),
   10:(1464355,686536,331858),
   15:(2701984,1690385,1099739),
   16:(2027317,2027316,2027317)}
B=10**6
L=F(M[0][0],B)
ALPHA=F('2555.3026')
R=F('.675')
U=F('1.186')
T=F('1.098')
SECTIONS=[100,132,168,192,208,216,2372]  # hundredths except final endpoint
# Index S represents 1 in the radial, half-sum and squared half-difference variables.
S=10**7
W=11*S//10
CENTER=1142*S//1000
N=16384   # reciprocal step in cosine
def ceildiv(a,b):
    return -((-a)//b)

def basic():
    assert __debug__
    pi_check()
    assert all(a>=0 and c>=0 and a*c>=b*b for a,b,c in M.values())
    J=ALPHA*(4*PI0*R**3/3-1)-72*L
    assert J>F('71.52') and J+ALPHA<2700
    print('gain over the bare two-point bound > 71.52 micro-units')
    # Diameter estimates on the common centers. For seven sectors
    # cos(2*pi/7)>0.62 by the alternating cosine series.
    z=2*PI1/7
    assert 1-z*z/2+z**4/24-z**6/720>F('.62')
    assert F('2.20')**2<5  # 2 - 2*cos(2*pi/5) = (5-sqrt(5))/2
    for i,k in enumerate([F('.76'),1,F('1.40'),2,3,4]):
        r=F(SECTIONS[i],100)
        rho2=U*U-r*r/4
        Z=(U*U-T*T)/r
        assert k*rho2+Z*Z<1
        if i==0:
            # corners of [0.87,1.08]^2 except equal radii
            lo,hi=F('.87'),F('1.08')
            assert T*T-F('1.32')**2/4>lo*lo and rho2<hi*hi
            assert lo*lo+hi*hi-2*F('.62')*lo*hi+Z*Z<1
    print('common-center bounds 6 5 4 3 2 1')

def values(i):
    # n! N^n P_n(i/N)
    u=[1,i]
    for j in range(2,17):
        u.append((2*j-1)*i*u[-1]-(j-1)**2*N*N*u[-2])
    return u

def make_range(j):
    # Each table entry is a bound on the polynomial over the full cosine interval.
    den=values(N)
    D=den[-1]
    coeff=[(n,v[j]*(D//den[n])) for n,v in M.items() if v[j]]
    error=ceildiv(sum(abs(v[j])*(n-1)*n*(n+1)*(n+2) for n,v in M.items()),64*N*N)
    a=[]
    for i in range(-N,N+1):
        u=values(i)
        a.append(sum(k*u[n] for n,k in coeff)//D)
    low=[[min(x,y)-error for x,y in zip(a,a[1:])]]
    high=[[max(x,y)+1+error for x,y in zip(a,a[1:])]]
    step=1
    while 2*step<=2*N:
        v=low[-1]
        low.append([min(x,y) for x,y in zip(v,v[step:])])
        v=high[-1]
        high.append([max(x,y) for x,y in zip(v,v[step:])])
        step*=2
    return low,high

def minmax(table,l,h):
    j=(h-l).bit_length()-1
    k=h-(1<<j)
    v,u=table[0][j],table[1][j]
    return min(v[l],v[k]),max(u[l],u[k])

def zz(l,h):
    return max(0,l,-h)**2,max(l*l,h*h)

def prodmax(l,h,u,v):
    return max(l*u,l*v,h*u,h*v)

def angular(Tables,r,s,a,b,e,g):
    # r<=opposite side<=s, a<=z<=b, e<=q<=g, all in units 1/S.
    # t+1=(4*A^2-r^2)/(2*(A^2-width^2*q)), A=center+width*z.
    t0=CENTER*25+a
    t1=CENTER*25+b
    lo=max(0,(N*(4*t0*t0-625*s*s))//(2*(t0*t0-S*e)))
    hi=min(2*N,ceildiv(N*(4*t1*t1-625*r*r),2*(t1*t1-S*g)))
    assert 0<=lo<=hi<=2*N
    if lo==hi:
        lo=max(0,lo-1)
        hi=min(2*N,hi+1)
    u,v=zz(a,b)
    top=minmax(Tables[0],lo,hi)[1]*S*S
    top+=2*S*prodmax(a,b,*minmax(Tables[1],lo,hi))
    top+=prodmax(u-S*g,v-S*e,*minmax(Tables[2],lo,hi))
    if top<=0:
        return 0
    wt=(W*W-u-S*e)**2-4*u*S*e
    assert wt>=0
    return ceildiv(top*wt,S*S*W**4)

diag=[F(sum(u[j] for u in M.values()),B) for j in range(3)]
@lru_cache(None)
def budget(r,s):
    l,h=F(r,S),F(s,S)
    H=small_h(PI0*l*l,PI1*h*h)
    c=PI1/12*(4*R+l)*max(0,2*R-l)**2
    u,v=(l-F('1.142'))*25,(h-F('1.142'))*25
    p,t=zz(u,v)
    w0=max(0,1-F(100,121)*t)
    w1=max(0,1-F(100,121)*p)
    d=diag[0]+2*max(diag[1]*u,diag[1]*v)+diag[2]*t
    A=ALPHA*c+max(d*w*w-24*L*w for w in (w0,w1))
    # Store floor even for a negative difference.
    assert isinstance(H-A,F)
    return (H-A)*B//1

def boxes(tab,l,h,m):
    stack=[(l,h,-W,W,0,W*W//S)]
    count=0
    while stack:
        r,s,a,b,e,g=stack.pop()
        count+=1
        a=max(a,(r-2*CENTER)*25//2)
        if a>b:
            continue
        g=min(g,(W-max(0,a,-b))**2//S+1)
        if e>g or S*e>(W-max(0,a,-b))**2:
            continue
        cap=budget(r,s)
        if cap>=0 and m*angular(tab,r,s,a,b,e,g)<=cap:
            continue
        if cap<0 or (s-r)*20>=max(b-a,(g-e)//10):
            if s-r<2:
                raise ArithmeticError((r,s,a,b,e,g,cap,'radial'))
            i=(s+r)//2
            stack.extend([(r,i,a,b,e,g),(i,s,a,b,e,g)])
        elif 10*(b-a)>=g-e and b-a>1:
            i=(a+b)//2
            stack.extend([(r,s,a,i,e,g),(r,s,i,b,e,g)])
        elif g-e>1:
            i=(e+g)//2
            stack.extend([(r,s,a,b,e,i),(r,s,a,b,i,g)])
        else:
            raise ArithmeticError((r,s,a,b,e,g,cap,'angular'))
    return count

def check():
    basic()
    tab=[make_range(j) for j in range(3)]
    ends=[v*S//100 for v in SECTIONS[:-1]]+[2372*S//1000]
    for i,(l,h) in enumerate(zip(ends,ends[1:])):
        print('common centers <=',6-i,'boxes',boxes(tab,l,h,6-i),flush=True)
    print('distinct radial intervals',budget.cache_info().currsize)
if __name__=='__main__':
    assert __debug__
    check()
