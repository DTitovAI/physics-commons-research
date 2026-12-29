"""Integer box certificate for the universal gap bound. No external packages."""
from math import isqrt
from collections import Counter

N = 10**10
G = 345*N//1000
H = N//2
Q = N//4

def up(x): return (x+N-1)//N
def E(P):
    # Upper extension of the maximal 3rd coefficient, scaled by N.
    if 3*P<=N: return (N+26)//27+(N-3*P+17)//18
    if P>=N: return 0
    h=isqrt((3*P-N)*N//2)
    return ((N+2*h)*(N-h)**2+27*N*N-1)//(27*N*N)

def test(box):
    c,C,r,R,k,K=box
    D=C-G
    cl=c*c//N
    ch=up(C*C)
    rl=r*r//N
    rh=up(R*R)
    r3=rl*r//N
    y0=(cl*cl//N)*r3//N
    if 4*y0*N*N>D*(N+D)**2: return 1
    ss=isqrt(N**2-(N**4+4*r*r-1)//(4*r*r))
    # r*(1-r)/(2r-1/2) decreases on this interval.
    b=(R*(N-R)*(N+k*ss//N))**2//((2*R-H)**2*(N*N-k*k)*N)
    if b*N>rh*(N-cl):return 2
    D2=up(D*D)
    y1=cl*r3//N
    # Two upper chords, one endpoint at a time
    # Subtract the main term before forming the enclosure.
    j0=isqrt(r3*N)
    j1=isqrt(((R*R//N)*R//N)*N)
    offset=max(0,(j0*cl//N)-D2)
    # r^(3/2) - r² has a single maximum, hence its minimum at an endpoint.
    coefficient=max(0,min(j0-up(r*r),j1-rh))
    w=[]
    for A,a in [(0,0),(N-cl,N-ch)]:
        V=up(rh*ch)+(N-rl+up((rh-Q)*A)-3*b+3)//4
        P=rl*cl//N+(N-rh+(rl+Q)*a//N+5*b)//4
        v0=max(V,D2)
        shift=max(D2-j0*cl//N,V-up(rh*ch)-coefficient*cl//N)
        f=up(2*shift*(D2 if shift>=0 else (c-G)**2//N))-offset*offset//N+up(8*D*up(K*E(P)))
        if w and f<0 and w[0][0]<0:return 3
        v1=max(D2,up(rh*((N+ch+1)//2))+V-up(rh*ch))
        def cubic(v,y):
            z=isqrt(N*v)+1
            return up(up(D*(2*z-D))*v)-y
        h=max(cubic(v0,y0),cubic(v1,y1))
        w.append((f,h))
    (f,h),(F,j)=w
    if max(h,j)<0:return 4
    if f>=0 and h>=0 or F>=0 and j>=0:return 0
    if f>=0 and j>=0 and f*j>=F*h:return 0
    if F>=0 and h>=0 and F*h>=f*j:return 0
    return 5

def run():
    todo=[(G,N,H,N,0,N)]
    ctr=Counter()
    smallest=N
    while todo:
        a=todo.pop()
        i=test(a)
        if i:
            ctr[i]+=1
            continue
        j=max((0,2,4),key=lambda j:(a[j+1]-a[j])*(6 if j==0 else 9 if j==2 else 1))
        m=(a[j]+a[j+1])//2
        if m==a[j]:raise ArithmeticError(a)
        smallest=min(smallest,m-a[j])
        todo.append(a[:j]+(m,)+a[j+1:])
        todo.append(a[:j+1]+(m,)+a[j+2:])
    print('scale',N,'gap',G,'leaves',sum(ctr.values()),'minimum half-width',smallest)
    print('by test',sorted(ctr.items()))
if __name__=='__main__':run()
