"""Independent numerical degree cross-check using oriented spherical triangles."""
import math as m

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def area(a,b,c):
    cross = tuple(b[(j+1)%3]*c[(j+2)%3]-b[(j+2)%3]*c[(j+1)%3] for j in range(3))
    return 2*m.atan2(dot(a,cross),1+dot(a,b)+dot(a,c)+dot(b,c))

def data(z,x,n,mass):
    w = (1-complex(m.cos(z),-m.sin(z))+(1+complex(m.cos(z),-m.sin(z)))*m.sin(n*x))/2
    a = (w.real,-w.imag,mass+m.cos(n*x))
    r = m.sqrt(dot(a,a))
    return tuple(v/r for v in a)

def degree(n,mass,N):
    T = m.tau/N
    s = [[data((i+.237)*T,(j+.559)*T,n,mass) for j in range(N)] for i in range(N)]
    total = 0
    for i in range(N):
        for j in range(N):
            a,b,c,d = s[i-1][j-1],s[i][j-1],s[i][j],s[i-1][j]
            total += area(a,b,c)+area(c,d,a)
    return total/(4*m.pi)

for N in (25,47):
    for mass in (-2,0,2):
        vals=[]
        for n in range(-3,4):
            v = degree(n,mass,N)
            expected = n if mass==0 else 0
            assert abs(v-expected) < 1.e-10
            assert round(v)%2 == int((mass+1)*(mass+(-1)**n) < 0)
            vals.append(round(v))
        print(N,mass,vals)
