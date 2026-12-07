"""Exact two-step strip coefficient and direct small-strip checks. Python 3.9+."""
from itertools import product
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Assertions are required. Do not use -O.")
pairs=list(product(range(2),repeat=2))
events=list(product(range(3),range(3),range(2),range(2)))
zero=(0,0,0,0)
def step(w,event):
    x,y,e,o=event
    z=[min(w[2*a+b]+x*a+y*(1-d)+(a^c)+(b^d)+e*(c^b)
           for a,b in pairs) for c,d in pairs]
    out=[min(z[2*c+d]+(c^a)+(d^b)+o*(c^b)
             for c,d in pairs) for a,b in pairs]
    inc=min(out)
    return tuple(v-inc for v in out),inc

def raw_min(cells):
    # Independent evaluation of the undirected cut. Free left and right ends.
    # Vertices 4*i to 4*i+3 are F1,G1,F2,G2. Endpoints -2 and -1 carry 0 and 1.
    edges=[]
    for i,(x,y,e,o) in enumerate(cells):
        k=4*i
        edges.extend([(-2,k,x),(k+3,-1,y),(k,k+1,1),(k+2,k+3,1),(k+1,k+2,e)])
        if i+1<len(cells):
            edges.extend([(k+1,k+4,1),(k+3,k+6,1),(k+1,k+6,o)])
    def price(bits):
        t=bits+(0,1)
        return sum(c*(t[i]^t[j]) for i,j,c in edges)
    return min(map(price,product(range(2),repeat=4*len(cells))))

def brute():
    count=0
    for n in (1,2):
        for word in product(events,repeat=n):
            w=zero
            v=0
            for i,(x,y,e,o) in enumerate(word):
                w,inc=step(w,(x,y,e,o if i+1<n else 0))
                v+=inc
            assert v==raw_min(word)
            count+=1
    print("All",count,"one- and two-column cases agree with exhaustive labellings.")

states=[zero]
T=[]
for w in states:
    row=[]
    for event in events:
        x,y,e,o=event
        dest,inc=step(w,event)
        if dest not in states:
            states.append(dest)
        row.append((states.index(dest),inc,(1+(x==1))*(1+(y==1)),x+y+e+o))
    assert sum(t[2] for t in row)==64
    T.append(row)
N=len(states)
assert N==16
reaching={states.index((0,1,1,0))}
for _ in range(N):
    reaching |= {i for i,r in enumerate(T) if any(j in reaching for j,_,_,_ in r)}
assert len(reaching)==N

def solve(p):
    # Poisson equation g + h(i) = E[inc + h(j) | i], h(0)=0.
    a=[[Q(i==j) for j in range(N)]+[Q(0)] for i in range(N)]
    for i,row in enumerate(T):
        prob=Q(0)
        for j,inc,m,count in row:
            t=m*(1-p)**count*p**(6-count)
            a[i][j]-=t
            a[i][-1]+=t*inc
            prob+=t
        assert prob==1
        a[i][0]=Q(1)
    for j in range(N):
        k=next(i for i in range(j,N) if a[i][j])
        a[j],a[k]=a[k],a[j]
        a[j]=[v/a[j][j] for v in a[j]]
        for i in range(N):
            if i!=j and a[i][j]:
                t=a[i][j]
                a[i]=[v-t*u for u,v in zip(a[j],a[i])]
    g=a[0][-1]
    h=[Q(0)]+[r[-1] for r in a[1:]]
    for i,row in enumerate(T):
        assert g+h[i]==sum(m*(1-p)**n*p**(6-n)*(inc+h[j]) for j,inc,m,n in row)
    return g,h

def check_haar_counts(p):
    # Count the squared Z strings retained from every previous location pattern.
    mean=Q(0)
    for bits in product(range(2),repeat=4):
        m=sum(bits)
        u=2**sum(bits[:2])-1
        v=2**sum(bits[2:])-1
        mean+=p**m*(1-p)**(4-m)*(Q(3*(u+v),15)+Q(9*u*v,225))/15
    a=(2*p+p*p)/5
    assert mean==(2*a+a*a)/15
    return mean*p/2

if __name__=="__main__":
    brute()
    print("Reachable states:",N,"and all reach (0,1,1,0).")
    for p in (Q(1,10),Q(1,4),Q(1,2),Q(3,4)):
        g,h=solve(p)
        gamma1=2*(1-p)*(1+p)**2/(1+3*p+p*p+p**3)
        correction=check_haar_counts(p)
        assert 0<g<gamma1<2*(1-p)
        print("p =",p,"gamma_1 =",gamma1,"gamma_2 =",g,"entropy saving >=",correction)
        if p==Q(1,2):
            assert g==Q(3144738,4460503) and correction==Q(3,320)
            print("Poisson witness h at p=1/2 in lexicographic order")
            for w,t in sorted(zip(states,h)):
                print(w,t)
    print("PASS: finite identities and strip certificates only. See proof.md for the theorems.")
