"""Build explicit finite shared-randomness models, using only the standard library.
Integrate the continuous blocks on finite menus by splitting at all response changes.
Floating-point regression tests, independent of the uniform inequalities in check.py.
"""
from math import pi,atan2,sin,cos,fsum,sqrt
from cmath import rect
if not __debug__:
    raise SystemExit('Enable assertions')
d,K,ell,eta=.05,1.8,.805,2/3
erase=(0.,0.,1.)
plus=(1.,0.,0.)
minus=(0.,1.,0.)
def pm(p): return (p,1-p,0.)
def pe(p): return (p,0.,1-p)
def me(p): return (0.,p,1-p)
def dot(a,b): return (a*b.conjugate()).real
def unit(z): return z/abs(z) if z else 1+0j
def h(z): return 1/(1+abs(z)**2)
def bounded(x):
    assert -3e-12<=x<=1+3e-12, x
    return max(0.,min(1.,x))
def halves(a,b):
    return [(x,y) for x,y in zip(a,b) if y>x]
def intervals(points):
    p=sorted(set(points))
    return halves(p,p[1:])

def arcs(a,b):
    # On each arc all signs are fixed, and the positive part is linear in n.
    cuts=[0,2*pi]
    for z in a+b:
        arg=atan2(z.imag,z.real)
        cuts.extend([(arg-pi/2)%(2*pi),(arg+pi/2)%(2*pi)])
    for x,y in intervals(cuts):
        center=rect(1,(x+y)/2)
        radius=(y-x)/2
        average=center*(sin(radius)/radius)
        yield radius/pi,[max(0.,dot(u,average)) for u in a],[int(dot(v,center)>0) for v in b]

def ordered(x,y):
    for coord in (lambda z:z.real,lambda z:z.imag):
        a,b=list(map(coord,x)),list(map(coord,y))
        bins=intervals([-d,d]+[min(d,max(-d,z)) for z in a+b])
        for i,(r0,r1) in enumerate(bins):
            for j in range(i,len(bins)):
                s0,s1=bins[j]
                mass=(r1-r0)*(s1-s0)*(1 if i==j else 2)
                yield mass,[v<=r0 for v in a],[w>=s1 for w in b]
                yield mass,[v>=s1 for v in a],[w<=r0 for w in b]

def sums(rows,side,size,coord=None):
    def charge(m,x):
        return m*(x if coord is None else x[coord])
    return [fsum(charge(r[0],r[side][i]) for r in rows) for i in range(size)]

def template(x,y,q):
    # Zero response placeholders for outer first inputs. Opposite inputs unrestricted.
    a=[z/q if abs(z)/q<=K else 0j for z in x]
    b=[w.conjugate() for w in y]
    v=[min(abs(z),d)*unit(z) for z in a]
    e=[max(0.,abs(z)-d)/(K-d) for z in a]
    def out(m,f,g):
        return (m,[h(z)*p for z,p in zip(x,f)],[h(w)*p for w,p in zip(y,g)])
    for m,f,g in ordered(v,b):
        yield out(m,f,g)
    for m,f,g in arcs(list(map(unit,a)),list(map(unit,b))):
        yield out(4*pi*d*(K-d)*m,[r*p for r,p in zip(e,f)],
                  [(1-abs(w)/d*(2*s-1))/2 for w,s in zip(y,g)])
    yield out((K-d)**2*d*d/(1+d*d),[r*r for r in e],[max(0.,1-abs(w)**2/(d*d)) for w in y])

def orientation(x,y,q,F,B):
    inner=lambda z:abs(z)/q<=K
    def U(z):
        t=abs(z)/q
        return h(z)*(1+t*t-max(t-d,0.)**2/(1+d*d))
    rows=[]
    for m,a,b in F:
        rows.append((m/2,[pe(p) if inner(z) else plus for z,p in zip(x,a)],
                     [pm(1-p) if inner(w) else erase for w,p in zip(y,b)]))
    rows.append((.5,[pe(bounded(U(z)-p)) if inner(z) else plus for z,p in zip(x,sums(F,1,len(x)))],
                 [plus if inner(w) else erase for w in y]))
    p=ell-.5-3*d*(K-d)
    P=sums(rows,2,len(y),0)
    rows.append((p,[erase if inner(z) else plus for z in x],
                 [pe(bounded((ell-v)/p)) if inner(w) else erase for w,v in zip(y,P)]))
    for m,a,b in B:
        rows.append((m,[me(v/2) if inner(z) else pm(1-v) for z,v in zip(x,b)],
                     [pe(v) if inner(w) else erase for w,v in zip(y,a)]))
    rows.append((1-ell,[erase if inner(z) else plus for z in x],
                 [pe(bounded((U(w)-v-ell)/(1-ell))) if inner(w) else erase for w,v in zip(y,sums(B,1,len(y)))]))
    assert fsum(m for m,_,_ in rows)<=2.46
    return rows

def layer(t):
    k=-1
    while t>2**(k+1)*K:
        k+=1
    return k

def radial(x,y,q):
    T=d/q
    a,b=[[abs(z)/q for z in arm] for arm in (x,y)]
    la,lb=[list(map(layer,t)) for t in (a,b)]
    for k in range(layer(T)+1):
        R=2**(k+1)*K
        f=[h(z) if r==k else 0. for z,r in zip(x,la)]
        g=[h(w)*(1 if r>k else .5 if r==k else 0) for w,r in zip(y,lb)]
        if not any(f) or not any(g):
            continue
        yield 1.,[pm(p*max(0.,1-q*t*T)**2) for p,t in zip(f,a)],[pm(p) for p in g]
        cuts=[0.,T]+[u for u in b if 0<u<T]+[1/(q*t) for t in a if t>0 and q*t*T>1]
        for v0,v1 in intervals(cuts):
            # Both row integrands, including the measure density, are piecewise affine.
            v=(v0+v1)/2
            yield 2*q*R*(v1-v0),[pm(p*(t/R)*max(0.,1-q*t*v)) for p,t in zip(f,a)],[
                pm(p*(u<=v0)) for p,u in zip(g,b)]
            yield 2*(q*R)**2*v*(v1-v0),[pm(p*(t/R)**2*max(0.,1-1/(q*t*v))) if p else minus for p,t in zip(f,a)],[
                pm(p*(u>=v1)) for p,u in zip(g,b)]

def switch(blocks):
    return [(m,b,a) for m,a,b in blocks]

def rare(x,y,q):
    T=d/q
    F=list(template(x,y,q))
    B=list(template(y,x,q))
    L=orientation(x,y,q,F,B)
    R=orientation(y,x,q,B,F)
    rows=L+switch(R)
    outer=lambda z: abs(z)/q>K
    def fill(a,b):
        return [(1.5*T*T,[pm(h(z)*(max(0.,abs(z)/q-d)/T)**2/(1+d*d)) if not outer(z) else minus for z in a],
                 [me(eta)]*len(b))]
    rows+=fill(x,y)+switch(fill(y,x))
    if T<=K:
        return rows
    O=list(radial(x,y,q))+switch(radial(y,x,q))
    for m,f,g in arcs(list(map(unit,x)),[unit(w.conjugate()) for w in y]):
        O.append((4*pi*q*T*T*m,
                  [pm(h(z)*abs(z)/d*p) if outer(z) else minus for p,z in zip(f,x)],
                  [pm(h(w)*abs(w)/d*p) if outer(w) else minus for p,w in zip(g,y)]))
    def duplicate(a,b,A,side):
        l=sums(A,1,len(a),0)
        o=sums(O,side,len(a),0)
        for m,f,g in A:
            yield m,[pm(s[0]) if outer(z) else minus for s,z in zip(f,a)],[me(s[2]) for s in g]
        for miss in [False,True]:
            L0=(1+T*T)/2 if miss else 1+T*T
            f=[]
            for z,i,j in zip(a,l,o):
                if outer(z):
                    assert i<=1.92
                    M=h(z)*(1+(abs(z)/q)**2)
                    f.append(pm(bounded(((M/2-i) if miss else (M-i-j))/L0)))
                else:
                    f.append(minus)
            yield L0,f,[erase if miss else minus]*len(b)
    return rows+O+list(duplicate(x,y,L,1))+switch(duplicate(y,x,R,2))
def regular(x,y,q):
    rows=[]
    unitmass=eta**2/(1+q*q)
    def pair(m,f,g,a,b):
        def single(out,z,p):
            r=h(z)*p
            return pe(r) if out==0 else me(r)
        rows.append((m*unitmass,[single(a,z,p) for z,p in zip(x,f)],[single(b,w,p) for w,p in zip(y,g)]))
    for side,a,b in [(0,q,1.),(1,1.,q)]:
        pair(a*a-4*q*d*d,[1.]*len(x),[1.]*len(y),side,side)
        for part in (lambda z:z.real,lambda z:z.imag):
            for sign in [1,-1]:
                pair(4*q*d*d,[(1+sign*part(z)/d)/2 for z in x],
                     [(1+sign*part(w.conjugate())/d)/2 for w in y],side,side)
        pair(b*b*d**4,[(abs(z)/d)**2 for z in x],[(abs(w)/d)**2 for w in y],side,side)
    for m,f,g in ordered(x,[q*w.conjugate() for w in y]):
        pair(m,f,g,0,1)
    for m,f,g in ordered(y,[q*z.conjugate() for z in x]):
        pair(m,g,f,1,0)
    length=eta*(1-eta)
    def remaining(a,side):
        p,m=[sums(rows,side,len(a),r) for r in range(2)]
        vals=[]
        for z,s,t in zip(a,p,m):
            w=eta*h(z)/(1+q*q)
            f=(w*(q*q+abs(z)**2)-s)/length
            g=(w*(1+q*q*abs(z)**2)-t)/length
            vals.append((f,g,1-f-g))
        return vals
    a,b=remaining(x,1),remaining(y,2)
    rows.extend([(length,a,[erase]*len(y)),(length,[erase]*len(x),b)])
    return rows

def computed(x,y,q):
    small=q<.2
    rows=rare(x,y,q) if small else regular(x,y,q)
    weight=eta**2*q*q/(1+q*q) if small else 1.
    length=fsum(v for v,_,_ in rows)*weight
    assert (9 if small else 1)*length <=1+1.e-13
    # Conditional on the flagged original branch, the other three flag pairs
    # have relative weights 2, 2, 4. The no-plus contributions are accumulated
    # from their actual local responses, without reading any target entry.
    tables=[[[0.]*9 for w in y] for z in x]
    def add(m,a,b):
        assert m>=0
        for ans in (a,b):
            for r in ans:
                assert abs(sum(r)-1)<1e-12 and min(r)>=-1e-12
        for i,f in enumerate(a):
            for j,g in enumerate(b):
                t=tables[i][j]
                for r,p in enumerate(f):
                    if p:
                        k=m*p
                        t[3*r]+=k*g[0]
                        t[3*r+1]+=k*g[1]
                        t[3*r+2]+=k*g[2]
    for mass,a,b in rows:
        m=mass*weight
        add(m,a,b)
        if small:
            aa,bb=([me(1-s[2]) for s in arm] for arm in (a,b))
            au,bu=([me((1+s[2])/2) for s in arm] for arm in (a,b))
            add(2*m,aa,bu)
            add(2*m,au,bb)
            add(4*m,au,bu)
    r=me(eta) if small else erase
    add(1-(9 if small else 1)*length,[r]*len(x),[r]*len(y))
    return tables,len(rows)

def expected(z,w,q):
    # Contract the Schmidt state directly with normalized bras, before losses.
    def bras(z):
        c=1/sqrt(1+abs(z)**2)
        return [(c*z.conjugate(),c),(c,-c*z)]
    tab=[0.]*9
    for i,(a,b) in enumerate(bras(z)):
        for j,(r,s) in enumerate(bras(w)):
            p=abs(a*r+q*b*s)**2/(1+q*q)
            tab[3*i+j]+=eta**2*p
            tab[3*i+2]+=eta*(1-eta)*p
            tab[6+j]+=eta*(1-eta)*p
            tab[8]+=(1-eta)**2*p
    return tab

def menu(q,phase,N):
    p=[0j,d,-d,1j*d,-1j*d]
    for t in [d*q,.999*K*q,K*q,1.001*K*q,2*K*q,2.01*K*q,8*K*q,sqrt(q)]:
        if t<=d:
            p.extend([t,-t,rect(t,phase)])
    # Include correlated and unrelated scales in the same menu.
    for k in range(N):
        p.append(rect(d*(.97**(k+1)),phase+1.7*k))
    return p

def run():
    total=blocks=0
    largest=0.
    for q in [1, .2, .199999, 1/36, .027777, .008, .0025, .001, 1.e-5, 1.e-9]:
        x=menu(q,.918,7)
        y=menu(q,-2.072,5)
        tab,n=computed(x,y,q)
        blocks+=n
        total+=9*len(x)*len(y)
        error=0.
        for i,z in enumerate(x):
            for j,w in enumerate(y):
                actual=tab[i][j]
                target=expected(z,w,q)
                assert min(actual)>=-2.e-14 and abs(fsum(actual)-1)<4.e-12
                for k,(a,b) in enumerate(zip(actual,target)):
                    # Test cells of tiny absolute mass on their natural scale.
                    scale=1.
                    if k//3==0: scale=min(scale,q*q+abs(z)**2)
                    if k%3==0: scale=min(scale,q*q+abs(w)**2)
                    if k==0: scale=min(scale,(q+abs(z*w))**2)
                    err=abs(a-b)/scale
                    assert err<3.e-11,(q,z,w,k,a,b,scale,err)
                    error=max(error,err)
        largest=max(largest,error)
        print("q=%g menus=%dx%d blocks=%d OK"%(q,len(x),len(y),n))
    print("All %d cells of %d tables checked, %d blocks before flag expansion."%(total,total//9,blocks))
    assert largest<3.e-11
    print("Maximum scaled error < 3e-11.")
if __name__=="__main__":
    run()
