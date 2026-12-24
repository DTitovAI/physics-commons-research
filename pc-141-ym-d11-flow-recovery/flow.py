"""Ordered noncommuting plaquette and force identities on the periodic lift."""
import itertools, json, math, random

rng = random.Random(37725)
one = (1., 0., 0., 0.)
def add(*q):
    return tuple(sum(x) for x in zip(*q))
def scale(c,x):
    return tuple(c*u for u in x)
def sub(x,y):
    return add(x,scale(-1,y))
def norm(x):
    return math.sqrt(sum(u*u for u in x))
def inv(x):
    return (x[0],-x[1],-x[2],-x[3])
def im(x):
    return (0.,)+x[1:]
def mul(*q):
    acc=one
    for w,x,y,z in q:
        a,b,c,d=acc
        acc=(a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y, a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)
    return acc
def unit():
    x=tuple(rng.gauss(0.,1.) for _ in one)
    return scale(1/norm(x),x)
def ad(u,x):
    return mul(u,x,inv(u))
n=5
dirs=(-4,-3,-2,-1,1,2,3,4)
orig=(0,0,0,0)
edges={(z,i):unit() for z in itertools.product(range(n),repeat=4) for i in range(1,5)}
def step(z,i):
    a=list(z)
    a[abs(i)-1]=(a[abs(i)-1]+(1 if i>0 else -1))%n
    return tuple(a)
def u(z,i):
    return edges[z,i] if i>0 else inv(edges[step(z,i),-i])
def travel(z,seq):
    a=one
    for i in seq:
        a=mul(a,u(z,i))
        z=step(z,i)
    return a
def h(z,i,j):
    return travel(z,(i,j,-i,-j))
def force(z,i):
    return im(add(*(h(z,i,j) for j in dirs if abs(j)!=abs(i))))
def tr(z,i,f):
    return ad(u(z,i),f(step(z,i)))
err={}
def check(label,v,w):
    err[label]=max(err.get(label,0.),norm(sub(v,w)))
count=0
for i,j in itertools.product(dirs,repeat=2):
    if abs(i)==abs(j):
        continue
    z=orig
    face=h(z,i,j)
    q=sub(face,one)
    f=lambda p:h(p,i,j)
    check('opposite',h(z,i,-j),inv(tr(z,-j,f)))
    check('force',force(z,i),im(add(*(sub(h(z,i,k),tr(z,-k,lambda p:h(p,i,k))) for k in range(1,5) if k!=abs(i)))))
    outside=[tr(z,-j,f),tr(z,i,f),ad(face,tr(z,j,f)),ad(face,tr(z,-i,f))]
    total=im(sub(scale(4,face),add(*outside)))
    for k in dirs:
        if abs(k) in (abs(i),abs(j)):
            continue
        y=z
        prefix=one
        sides=[]
        for e in (i,j,-i,-j):
            sides.append(ad(prefix,h(y,e,k)))
            prefix=mul(prefix,u(y,e))
            y=step(y,e)
        check('cube',mul(*reversed(sides)),mul(face,inv(tr(z,k,f))))
        total=add(total,im(add(*sides)))
    y=z
    prefix=one
    direct=scale(0,one)
    for e in (i,j,-i,-j):
        direct=add(direct,ad(prefix,force(y,e)))
        prefix=mul(prefix,u(y,e))
        y=step(y,e)
    check('all_faces',total,direct)
    X=unit()
    Y=ad(travel(z,(j,i)),X)
    check('commutator',sub(ad(travel(z,(i,j)),X),Y),add(mul(q,Y),mul(Y,inv(q)),mul(q,Y,inv(q))))
    m=step(z,-j)
    def c(x):
        return sub(tr(x,j,f),f(step(x,j)))
    d=sub(tr(m,j,f),f(m))
    rem=sub(d,ad(inv(u(m,j)),d))
    check('divergence',add(c(z),sub(tr(z,-j,f),f(m))),add(sub(c(z),c(m)),rem))
    count+=1
assert count==48 and max(err.values())<1e-11,err
print(json.dumps(dict(planes=count,checks=sorted(err),all_within_1e_11=True)))
