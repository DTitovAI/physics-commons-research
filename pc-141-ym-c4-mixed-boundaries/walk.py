"""Deterministic noncommuting matrix checks at time zero. Standard library only."""
import math, cmath, random, json

rnd=random.Random(17423)

def make(f):
    return [[f(i,j) for j in range(N)] for i in range(N)]

def mm(a,b):
    return make(lambda i,j: sum(a[i][k]*b[k][j] for k in range(N)))

def star(a):
    return make(lambda i,j: a[j][i].conjugate())

def tr(a):
    return sum(a[i][i] for i in range(N))

def norm(a):
    return math.sqrt(sum(abs(v)**2 for row in a for v in row))

def sub(a,b):
    return make(lambda i,j: a[i][j]-b[i][j])

def path(edges):
    v=unit
    for e in edges:
        v=mm(v,e)
    return v

def transport(g,b):
    return path([star(g),b,g])

def link():
    a=unit
    for _ in range(5):
        i,j=rnd.sample(range(N),2)
        t=rnd.uniform(-1,1)
        z=cmath.exp(1j*rnd.uniform(-3,3))*math.sin(t)
        h=make(lambda k,l: int(k==l))
        h[i][i]=h[j][j]=math.cos(t)
        h[i][j],h[j][i]=z,-z.conjugate()
        a=mm(a,h)
    assert norm(sub(mm(star(a),a),unit))<1e-12
    return a

def diagonal(h):
    return make(lambda i,j: cmath.exp(1j*h*ev[i]) if i==j else 0)

def setup(rows):
    return [[mm(path(rows[0][:x]),path(yedges[x][:y]))
             for x in range(L)] for y in range(L+1)]

def value(rows):
    return sum(tr(path(row)) for row in rows)/(L+1)

def changed(rows,h):
    g=setup(rows)
    e=diagonal(h)
    return [[mm(transport(g[y][x],e),rows[y][x])
             for x in range(L)] for y in range(L+1)]

def defect(a,b):
    return max(norm(sub(u,v)) for row,col in zip(a,b) for u,v in zip(row,col))

count=0
for N in (2,3):
    ev=[1/math.sqrt(2),-1/math.sqrt(2)]+[0]*(N-2)
    unit=make(lambda i,j:int(i==j))
    B=make(lambda i,j:ev[i]*int(i==j))
    for L in (6,10):
        yedges=[[link() for y in range(L)] for x in range(L)]
        rows=[[link() for x in range(L)] for y in range(L+1)]
        g=setup(rows)
        assert defect(changed(changed(rows,0.23),-0.14),changed(rows,0.09))<2e-11
        assert defect(changed(changed(rows,0.13),-0.13),rows)<2e-11
        shift=cmath.exp(2j*math.pi/N)
        shifted=[[make(lambda i,j: (shift if k==2 else 1)*u[i][j])
                  for k,u in enumerate(row)] for row in rows]
        assert abs(value(shifted)-shift*value(rows))<1e-12
        derivative=0j
        for y,row in enumerate(rows):
            for x in range(L):
                a=g[y][x]
                loop=path([a]+row[x:]+row[:x]+[star(a)])
                derivative+=1j*tr(mm(B,loop))/(L+1)
        h=1e-5
        measured=(value(changed(rows,h))-value(changed(rows,-h)))/(2*h)
        assert abs(measured-derivative)<1e-7
        # Check the face generator with different, noncommuting axes.
        for k in range(20):
            p,q,g1,g2=link(),link(),link(),link()
            c,d=rnd.random(),rnd.random()
            F=transport(g1,make(lambda i,j:c*B[i][j]))
            H=transport(g2,make(lambda i,j:d*B[i][j]))
            def generator(a):
                diff=sub(mm(F,a),mm(a,H))
                return make(lambda i,j:1j*diff[i][j])
            def face(t):
                return tr(path([transport(g1,diagonal(c*t)),p,
                                transport(g2,diagonal(-d*t)),star(q)])).real
            z=tr(mm(generator(generator(p)),star(q))).real
            t=0.0004
            assert abs((face(t)+face(-t)-2*face(0))/t**2-z)<2e-6
            bound=norm(generator(q))
            assert abs(z)<=bound*(bound+2*norm(sub(p,q)))+1e-12
            count+=1
print(json.dumps(dict(group_sizes=[2,3],lengths=[6,10],charge_and_flow_cases=4,
                      response_checks=4,second_derivatives=count),sort_keys=True))
