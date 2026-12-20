"""Certify a continuum of Werner priors with integer coefficient upper bounds."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from math import comb
from check import expand, sym, pauli

root=Path(__file__).resolve().parent
def counts(data,base=27):
    head,*trees=data.split('tree ')
    assert len(trees)==(10 if base==27 else 11)
    out=[([0]*7,[0]*7)]
    for t,s in enumerate(trees,1):
        line,rows=s.split('\n',1)
        assert int(line)==t
        vertices,pts=expand(head+rows.replace('leaf 1 ','leaf -1 ')+rows,base,len(trees)+1)
        assert pts==[vertices[t]]*2
        tree,leaves={},{}
        for row in rows.splitlines():
            tag,sign,path,*args=row.split()
            a=list(map(int,args))
            for k,h in enumerate(a[:5]):
                assert tree.setdefault(path[:k],h)==h
            leaves[path]=a[5:9]
        p,j=[0]*7,[0]*7
        for e in range(4096):
            path=''
            while len(path)<5:
                path+=str(sym(e,tree[path]))
            X,Z,C,accept=leaves[path]
            if not accept:
                continue
            z=sum(pauli(e,i)==0 for i in range(6))
            p[z]+=1
            j[z]+=int(not sym(e^C,Z) and not sym(e^C,X))
        assert tuple(sum(v*base**k for k,v in enumerate(a)) for a in (p,j))==vertices[t]
        out.append((p,j))
    assert out[-1][0]==[comb(6,k)*3**(6-k) for k in range(7)]
    return out

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c
def sub(a,b):
    return [x-y for x,y in zip(a,b)]
def power(a,k):
    x=[1]
    for _ in range(k):
        x=mul(x,a)
    return x

def build(name,path):
    subprocess.run(['c++','-std=c++17','-O3',str(root/(name+'.cpp')),'-o',str(path)],check=True)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def oracle(data):
    words=[]
    leaves=[]
    nodes=[]
    for line in data.splitlines():
        name,*v=line.split()
        a=list(map(int,v))
        if name=='w':
            assert sum(a)==32 and len(a)==7
            words.append(a)
        elif name=='f':
            assert len(a)==4 and 0<=min(a)<=max(a)<len(words)
            leaves.append(tuple(a))
        elif name=='d':
            assert a and not len(a)%2 and -len(leaves)<=min(a)<=max(a)<len(nodes)
            nodes.append(list(zip(a[::2],a[1::2])))
        else:
            assert name=='root' and a==[len(nodes)-1]
    assert (len(words),len(leaves),len(nodes))==(399,700,1668)
    def value(A,B):
        good=[dot(x,A) for x in words]
        cost=[dot(x,B) for x in words]
        z=[0]*len(nodes)
        for a,b,c,d in reversed(leaves):
            z.append(max(0,max(good[a],good[b],good[c],good[d])
                         -cost[a]-cost[b]-cost[c]-cost[d]))
        for i,node in enumerate(nodes):
            z[i]=max(z[a]+z[b] for a,b in node)
        return z[len(nodes)-1]
    return value

def basis(a,b,c,d):
    # t=(a+b*z)/(c+d*z), clear (c+d*z)^6 in every count.
    return [mul(power([a,b],k),power([c,d],6-k)) for k in range(7)]

def support(pairs,m,value,indices):
    def transform(row):
        return [dot(row,z) for z in zip(*m)]
    h=[(transform(p),transform(j)) for p,j in pairs]
    tests=0
    for (x,y),(u,v) in zip(h,h[1:]):
        dx,dy=sub(u,x),sub(v,y)
        assert min(dx)>=0 and dx[0]>0
        bound=sub(mul(dx,y),mul(dy,x))
        alist=list(zip(*(mul(dx,w) for w in m)))
        blist=list(zip(*(mul(dy,w) for w in m)))
        for k in indices:
            gap=value(alist[k],blist[k])-bound[k]
            assert gap==0,(tests,k,gap)
            tests+=1
    return tests

def poly(a,x):
    result=0
    for v in reversed(a):
        result=result*x+v
    return result

def homogeneous(a,n,d):
    return sum(v*n**i*d**(len(a)-1-i) for i,v in enumerate(a))

def crossing(low,high,value):
    from fractions import Fraction as F
    assert low[:-1]==high[:-2] and low[-1]==high[-1]
    x,y=low[-2]
    p,j=low[-1]
    u,v=high[-2]
    det=sub(mul(sub(v,y),sub(p,x)),mul(sub(j,y),sub(u,x)))
    g=[-243,-534,28,494,194,70,20,-30,1]
    assert det==[16*h for h in g]+[0]*4
    coeff=[dot(g,h) for h in zip(*(mul(power([29,30],k),power([1,1],8-k)) for k in range(9)))]
    assert coeff[0]<0<coeff[-1]
    assert sum(a*b<0 for a,b in zip(coeff,coeff[1:]))==1 and 0 not in coeff
    assert poly(g,F(2922,100))<0<poly(g,F(2923,100))
    N=29
    D=1
    for i in range(1200):
        N*=2
        D*=2
        if homogeneous(g,N+1,D)<=0:
            N+=1
    assert homogeneous(g,N,D)<=0<=homogeneous(g,N+1,D)
    print('Switch in t %.10f, input fidelity %.10f'%(N/D,N/(N+3*D)))
    # At the algebraic tie nonzero integer-polynomial gaps are separated
    # from zero. Test the old final line at a nearby rational number.
    m=[N**k*D**(6-k) for k in range(7)]
    dx,dy=dot(sub(p,x),m),dot(sub(j,y),m)
    assert dx>0
    gap=value([dx*q for q in m],[dy*q for q in m])-(dx*dot(y,m)-dy*dot(x,m))
    assert 0<=gap and (gap<<1050)<D**12
    print('Crossing rational support excess < 2^-1050 (unnormalized)')

def best_target(t,tar,pairs):
    from fractions import Fraction as F
    t=F(t)
    V=[(poly(a,t),poly(b,t)) for a,b in pairs]
    assert V[-1][0]==(t+3)**6
    if V[1][1]<tar*V[1][0]:
        return F(0)
    if V[-1][1]>=tar*V[-1][0]:
        return F(1)
    for (p,j),(u,v) in zip(V[1:],V[2:]):
        a=j-tar*p
        b=v-tar*u
        if a>=0>b:
            return (a*u-b*p)/(a-b)/(t+3)**6
    raise ValueError

def extra_tests(low,high):
    from fractions import Fraction as F
    x,y=low[1]
    co=[100*u-99*v for u,v in zip(y,x)]
    assert co==[-2373,-2360,-2365,-2376,1,0,1]
    for scale,a,b in [(10**12,819930900944,819930900945)]:
        assert poly(co,F(3*a,scale-a))<0<poly(co,F(3*b,scale-b))
    print("Minimum input fidelity for 99 percent lies in (0.819930900944,0.819930900945)")
    assert best_target(27,F(99,100),low)==F(74214119408,78750984375)
    assert best_target(13,F(99,100),low)==0
    for q in (82,85,90,91,93,95,97):
        vals=low if q<=90 else high
        print("Input",q,"percent, optimal P at 99 percent",best_target(F(3*q,100-q),F(99,100),vals))

def calculation(data1,data2,graph):
    low,high=counts(data1),counts(data2,32)
    value=oracle(graph)
    for i,(p,j) in enumerate(low):
        print('vertex',i,'p',*p,'j',*j)
    p,j=high[-2]
    print('extra vertex p',*p,'j',*j)
    print('Integer coefficient tests on [13,29]',support(low,basis(13,29,1,1),value,range(13)))
    print('Integer coefficient tests on [30,infinity)',support(high,basis(30,1,1,0),value,range(13)))
    print('Lower-side tests omitting top coefficient',support(low,basis(2900,2923,100,100),value,range(12)))
    print('Upper-side tests omitting constant',support(high,basis(2922,3000,100,100),value,range(1,13)))
    print('Shared first nine edges on [29,30]',support(low[:-1],basis(29,30,1,1),value,range(13)))
    crossing(low,high,value)
    p,j=low[1]
    assert 100*poly(j,13)<99*poly(p,13) and 100*poly(j,14)>99*poly(p,14)
    extra_tests(low,high)
    print('All checks passed')

if __name__=='__main__':
    assert __debug__
    with TemporaryDirectory() as d:
        f=Path(d)/'frontier'
        g=Path(d)/'interval'
        build('frontier',f)
        build('interval',g)
        def run(*args):
            return subprocess.check_output(list(map(str,args)),text=True)
        calculation(run(f,'all'),run(f,'high'),run(g))
