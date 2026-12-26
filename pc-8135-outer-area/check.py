"""Diagnostics for the signed area test. Python 3 standard library."""
from math import pi, sin, cos, tan, gcd

def signs():
    count = edge = 0
    for q in range(5,151):
        for p in range(1, q//2+1):
            if gcd(p,q)!=1 or q-2*p<2:
                continue
            a = pi*p/q
            lo, hi = [0.5*((cos(a)/sin(pi*j/q))**2-1) for j in (1,q//2)]
            assert hi < -1e-7
            if q-2*p==2:
                assert abs(lo)<1e-12
                edge += 1
            else:
                assert lo>1e-7
            count += 1
    print("rotations checked",count,"borderline",edge)

def solve(a,b):
    w = [list(row)+[v] for row,v in zip(a,b)]
    for i in range(len(w)):
        k=max(range(i,len(w)),key=lambda j:abs(w[j][i]))
        w[i],w[k]=w[k],w[i]
        assert abs(w[i][i])>1e-8
        w[i]=[x/w[i][i] for x in w[i]]
        for j in range(len(w)):
            if i!=j: w[j]=[x-w[j][i]*y for x,y in zip(w[j],w[i])]
    return [row[-1] for row in w]

# Solve (2) directly for a pentagon. Power-eight test functions are
# finite-smoothness surrogates at the seam. The proof uses interior bumps.
q=5
d=2*pi/q
c=.5/cos(d/2)**2
T=tan(d/2)
n=180
h=d/n
def shift(x):
    return [(x[(i+1)%q]-x[i-1])/(2*sin(d)) for i in range(q)]
def ax(x,t,y):
    return [u+t*v for u,v in zip(x,y)]
def mode(j):
    v=[cos(i*j*d)*(2/q)**.5 for i in range(q)]
    bv=shift(v)
    lam=4*sin(pi*j/q)**2
    table=[]
    target=0.
    for k in range(2*n+1):
        u=pi*k/(2*n)
        z,w=sin(u),cos(u)
        g=z**8
        dg=8*z**7*w*pi/d
        ddg=8*z**6*(7*w*w-z*z)*(pi/d)**2
        phi=[2*(g*y-dg*x)/(c*lam) for x,y in zip(v,bv)]
        vel=[2*(dg*y-ddg*x)/(c*lam) for x,y in zip(v,bv)]
        table.append((phi,vel,g,dg))
        if k%2:
            target+=h*(g*g*(lam/(4*T*sin(d))+sum(x*x for x in bv)/(c*lam))
                       + dg*dg*(1/(c*lam)-.5))
    return table,target

def integrate(tab,e,b):
    b=b+[-sum(b)]
    def rhs(k,H):
        phi,vel,g,dg=tab[k]
        a=[e*x+g*y for x,y in zip(phi,b)]
        r=[1+e*x+dg*y for x,y in zip(vel,b)]
        assert min(r)>.75
        gaps=[d+a[(i+1)%q]-a[i] for i in range(q)]
        sn=list(map(sin,gaps))
        cs=list(map(cos,gaps))
        out=[]
        area=0.
        for i in range(q):
            ri=(H[(i+1)%q]-H[i]*cs[i])/sn[i]
            li=(H[i]*cs[i-1]-H[(i-1)%q])/sn[i-1]
            m=(ri+li)/2
            out.append(r[i]*m)
            area+=.5*r[i]*(H[i]**2-m**2)
        return out+[area]
    H=[1.]*q+[0.]
    for k in range(0,2*n,2):
        f=rhs(k,H)
        g=rhs(k+1,ax(H,h/2,f))
        r=rhs(k+1,ax(H,h/2,g))
        s=rhs(k+2,ax(H,h,r))
        H=[a+h*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(H,f,g,r,s)]
    return H

def diagnostics():
    tab,_=mode(1)
    z=[0.]*(q-1)
    cols=[]
    for i in range(q-1):
        v=z.copy()
        v[i]=1e-6
        h1=integrate(tab,0,v)
        h2=integrate(tab,0,[-u for u in v])
        cols.append([(x-y)/2e-6 for x,y in zip(h1[:q-1],h2)])
    mat=list(zip(*cols))
    for j in (1,2):
        tab,target=mode(j)
        vals=[]
        errors=[]
        for e in (.0002,-.0002):
            b=z.copy()
            for _ in range(4):
                a=integrate(tab,e,b)
                b=ax(b,1.,solve(mat,[1-x for x in a[:q-1]]))
            a=integrate(tab,e,b)
            errors.append(max(abs(x-1) for x in a[:q]))
            vals.append((a[-1]-pi)/(e*e))
        avg=sum(vals)/2
        assert max(errors)<1e-10
        assert abs(avg-target)<.002*abs(target)
        assert (avg>0)==(j==1)
        print("mode",j,"formula %+.5f direct %+.5f"%(target,avg),
              "endpoint error < 1e-10")

if __name__=="__main__":
    signs()
    diagnostics()
