"""Exact rational tests of the forbidden-pair result. Python 3.9+, standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from collections import Counter

# (p100, p101, p010, p011, p000, p001), possibly unnormalized.
def chart(r):
    a, b = r[:2], r[2:4]
    return a,b,tuple(sum(r[i::2]) for i in (0,1))

def tests(r):
    a,b,c = chart(r)
    mass, ab = sum(r), sum(a)*sum(b)
    for i in (0,1):
        j = 1-i
        yield (mass*((c[i]-a[i]-b[i])**2-4*a[i]*b[i])+4*c[i]*ab,
               mass*(a[i]*(c[j]-a[j])+a[j]*b[j])-c[j]*ab,
               mass*(a[i]*b[i]+b[j]*(c[i]-b[i]))-c[i]*ab)

def local(r):
    assert len(r)==6 and min(r)>=0 and sum(r)>0
    return all(d>=0 and max(p,s)>=0 for d,p,s in tests(r))

def interval_test(r):
    """Independent sign decision. Keep all scalar bounds and compare roots exactly.
    Write t=z/N so Q_i has coefficients c_i, N(b_i-a_i-c_i), N^2 a_i - Nab.
    """
    a,b,c=chart(r)
    A,B,N=sum(a),sum(b),sum(r)
    if not A*B*prod(c): return True
    lo,hi=(A,1),(N-B,1)
    for i in (0,1):
        for u,v in [(N*a[i], c[i]),(N*(b[i]-c[i]),-c[i]),
                    (A*B-N*a[i],b[1-i]-a[i])]:  # v z >= u
            if v>0 and u*lo[1]>v*lo[0]: lo=u,v
            if v<0 and u*hi[1]>v*hi[0]: hi=-u,-v
            if v==0 and u>0: return False
    if lo[0]*hi[1]>hi[0]*lo[1]: return False
    # The rational endpoints are represented as zero-radius intervals
    # only on the side on which they constrain z.
    lower=[(*lo,0)]
    upper=[(*hi,0)]
    for i in (0,1):
        m=N*(c[i]+a[i]-b[i])
        disc=m*m-4*c[i]*(N*N*a[i]-N*A*B)
        if disc<0: return False
        lower.append((m,2*c[i],disc))
        upper.append((m,2*c[i],disc))
    for x,h,d in lower:
        for y,k,e in upper:
            # (x-sqrt(d))/h <= (y+sqrt(e))/k
            w=x*k-y*h
            j,k2=d*k*k,e*h*h
            if w>0 and w*w>j+k2 and (w*w-j-k2)**2>4*j*k2: return False
    return True

def candidates(a,b,c):
    A,B=sum(a),sum(b)
    if not A: return [F(0)]
    if not B: return [F(1)]
    if not prod(c): return [A]
    out=set()
    for i in (0,1):
        l,h=a[i]/c[i],1-b[i]/c[i]
        out.update([l,h,(l+h)/2])
        if a[i]!=b[1-i]: out.add((A*B-a[i])/(b[1-i]-a[i]))
    q=[((b[i]-a[i])/c[i],(a[i]-A*B)/c[i]) for i in (0,1)]
    if q[0][0]!=q[1][0]: out.add((q[1][1]-q[0][1])/(q[0][0]-q[1][0]))
    assert len(out)<=9
    return sorted(t for t in out if A<=t<=1-B)

def model(r):
    n=sum(r)
    r=tuple(F(v,n) for v in r)
    a,b,c=chart(r)
    for t in candidates(a,b,c):
        x=[v/t if t else F(0) for v in a]
        y=[v/(1-t) if t!=1 else F(0) for v in b]
        L=[max(0,j+k-i) for i,j,k in zip(c,x,y)]
        H=[min(j,k) for j,k in zip(x,y)]
        v=sum(x)*sum(y)
        z0=max(L[0],v-H[1])
        z=(z0,v-z0)
        if any(not l<=s<=h for l,s,h in zip(L,z,H)): continue
        # Each row has unconditional masses at xy=00,01,10,11 for one C.
        rows=[(w-u-vv+s,vv-s,u-s,s) for w,u,vv,s in zip(c,x,y,z)]
        q=[sum(col) for col in zip(*rows)]
        C=[vv/h if h else 0 for vv,h in zip(rows[1],q)]
        assert all(0<=p<=1 for p in C)
        return t,sum(x),sum(y),C
    raise ArithmeticError(r)

def replay(t,x,y,C):
    out=Counter()
    for h,i,j,k in product((0,1),repeat=4):
        z=C[2*i+j]
        out[h*i,(1-h)*j,k]+=(t if h else 1-t)*(x if i else 1-x)*(y if j else 1-y)*(z if k else 1-z)
    assert out[1,1,0]+out[1,1,1]==0 and sum(out.values())==1
    return tuple(out[s] for s in ((1,0,0),(1,0,1),(0,1,0),(0,1,1),(0,0,0),(0,0,1)))

def grid(N):
    for r in combinations(range(N+5),5):
        z=(-1,)+r+(N+5,)
        yield tuple(y-x-1 for x,y in zip(z,z[1:]))

def stress(N,reconstruct):
    count=passed=0
    for r in grid(N):
        count+=1
        ok=local(r)
        assert ok==interval_test(r),r
        if ok:
            passed+=1
            if reconstruct:
                assert tuple(N*x for x in replay(*model(r)))==r,r
    print('total',N,'laws',count,'passed',passed,'reconstructed',passed if reconstruct else 0)

if __name__=='__main__':
    stress(16,True)
    stress(32,False)
    for r in [(1,1,1,1,1,11),(12,28,28,7,30,35)]:
        print('patch',r,list(tests(r)),model(r))
        assert local(r)


def tube():
    t,x,y,C=model((1,1,1,1,1,11))
    def base():
        for h,i,j in product((0,1),repeat=3):
            mass=(t if h else 1-t)*(x if i else 1-x)*(y if j else 1-y)
            yield mass,(2*h*i-1,2*(1-h)*j-1,2*C[2*i+j]-1)
    def means(rows):
        return tuple(sum(p*v[i] for p,v in rows) for i in range(3))
    pairs=((0,1),(0,2),(1,2))
    def moments(rows,m):
        return tuple(sum(p*prod(v[i]-m[i] for i in ids) for p,v in rows) for ids in pairs+((0,1,2),))
    m=means(list(base()))
    l=F(99,100)
    a,b,c=B=tuple((1-l)*(1-abs(u)) for u in m)
    assert B==(F(1,400),F(1,400),F(3,800))
    rows=[(w,tuple(q+l*(z-q) for q,z in zip(m,v))) for w,v in base()]
    correction=[]
    probs=Counter()
    for w,(A,H,J) in rows:
        for u,v,f,g,h in product((-1,1),repeat=5):
            # Only two pair signs are needed.
            obs=(A+a*F(u+v+f*g,3),H+b*F(u+f*h,2),J+c*F(v+g*h,2))
            assert max(map(abs,obs))<=1
            correction.append((w/32,obs))
            for cell in product((-1,1),repeat=3):
                probs[cell]+=w*prod((1+i*j)/2 for i,j in zip(cell,obs))/32
    assert means(correction)==m and min(probs.values())>0 and sum(probs.values())==1
    delta=tuple(q-p for q,p in zip(moments(correction,m),moments(rows,m)))
    assert delta==(a*b/6,a*c/6,0,a*b*c/12)
    print('full-support correction',*(str(v) for v in delta),'minimum atom',min(probs.values()))
    print('output law in lexicographic order',*(str(probs[k]) for k in sorted(probs)))

def off_face():
    # For each normalized integer law with the fixed orientation evaluate (7).
    def robust(law):
        z=sum(law)
        c=[sum(law[i::2]) for i in (0,1)]
        a=[law[4+i]+law[6+i] for i in (0,1)]
        b=[law[2+i]+law[6+i] for i in (0,1)]
        d=law[6]+law[7]
        r=tuple(a+b+[c[i]-a[i]-b[i] for i in (0,1)])
        for i,(D,P,R) in enumerate(tests(r)):
            j=1-i
            if min(0,D)**2>4*d*z**5 or min(0,max(P,R))**2>d*z**5: return False
            if a[i]*c[j]+b[j]*c[i]-c[i]*c[j]>z*d: return False
        return True
    W=[3+792*int(i in (1,2,4)) for i in range(8)]
    assert sum(W)==2400 and not robust(W)
    print('W with 1 percent uniform noise rejected, D0',F(list(tests((W[4]+W[6],W[5]+W[7],W[2]+W[6],W[3]+W[7],W[0]-W[6],W[1]-W[7])))[0][0],sum(W)**3))
    count=0
    # All deterministic 2 by 2 tables for three independent binary edges.
    for A,B,C in product(range(16),repeat=3):
        out=[0]*8
        for h,x,y in product((0,1),repeat=3):
            k=4*((A>>(2*h+x))&1)+2*((B>>(2*h+y))&1)+((C>>(2*x+y))&1)
            out[k]+=(1+h)*(1+2*x)*(2+y)
        assert robust(out)
        count+=1
    print('robust inequalities on',count,'binary deterministic table triples passed')

def path_test():
    # W(x) for the sign description (x>0 or (x>0 and -x>0) or
    # (x+1/2>0 and -x-1/2>0)). The last impossible clause becomes
    # spuriously true after weak relaxation at -1/2.
    def weak(x):return x>=0 or x==F(-1,2)
    def sampled(x):
        vals=[]
        # path (1-t)x+t/2 from [-1,1]. Keep also an identically zero t^2 term.
        for b in (0,F(1,2)):
            K=1+1+b+1+F(1,2)
            for a in (x+b,F(1,2)-x,0):
                t=F(a)**2/(2*K*K)
                vals.append(weak((1-t)*x+t/2))
        return all(vals)
    assert weak(F(-1,2)) and not sampled(F(-1,2))
    assert all(sampled(F(i,200))==(i>=0) for i in range(-200,201))
    print('weak relaxation failure removed on 401 one-dimensional samples')

if __name__=='__main__':
    tube()
    off_face()
    path_test()
