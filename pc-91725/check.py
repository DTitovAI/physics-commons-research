"""Exact finite checks for the algebra in the proof. Python standard library."""
from fractions import Fraction as Q
from itertools import permutations
from math import prod

def dist(p,q):
    return sum(a!=b for a,b in zip(p,q))

def test(n):
    labels=tuple(range(n))
    words=list(permutations(labels))
    # The following are artificial overlaps, not purported square roots.
    # Include negative t and non-unit, signed gauge factors.
    for t in (Q(1,3),-Q(1,7)):
        r=[(-1)**j*(j+1) for j in labels]
        z=[[t*Q(r[b],r[a]) if a!=b else Q(1) for b in labels] for a in labels]
        A=z[0][1]*z[1][0]
        B=z[0][1]*z[1][2]*z[2][0]
        assert A**3==B**2 and B/A==t
        u=[Q(1)]+[z[0][j]/t for j in labels[1:]]
        for a in labels:
            for b in labels:
                if a!=b:
                    assert z[a][b]==t*u[b]/u[a]
        o=(0,)*(n-1)+(1,)
        change=(1,)+(0,)*(n-1)
        for f in words:
            def ratio(q):
                return prod(z[a][b] for a,b in zip(f,q))/t**dist(f,q)
            assert ratio(labels)==1
            assert ratio(o)==ratio(change)==u[0]**(n-1)*u[1]/prod(u)
        w=[t**(dist(g,o)-(n-1)) for g in words]
        assert w==[t if g[-1]==0 else (1/t if g[-1]==1 else 1) for g in words]
        # A position-symmetric convolution must preserve the contrast ratio.
        results=[]
        for i in (0,1,2):
            f=tuple(j for j in labels if j!=i)+(i,)
            results.append(sum(t**dist(f,g)*a for g,a in zip(words,w)))
        x,y,b=results
        assert x!=b and y!=b and (x-b)/(y-b)==-t
    spare=0
    for k in range(2,n):
        f=labels[:k]
        z=[[Q((i+1)**2+3*j+2,(i+1)**2+3*i+2) for j in labels] for i in range(k)]
        def amp(g):
            assert len(set(g))==k
            return prod(z[i][a] for i,a in enumerate(g))
        for g in permutations(labels,k):
            assert amp(g)>0
            spare+=1
        for i in range(k):
            for a in labels:
                g=list(f)
                if a>=k or a==i:
                    g[i]=a
                    assert amp(g)==z[i][a]
                else:
                    g[a]=k
                    v=amp(g)
                    g[i]=a
                    assert amp(g)/v==z[i][a]
    print('N',n,'permutations',len(words),'spare-letter inputs',spare,'two signed gauge tests OK')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    for n in range(3,7):
        test(n)
    S=list(permutations(range(3)))
    for t,sign in ((Q(1,3),1),(Q(2,5),-1)):
        c=[1+3*t**4+2*t**6,None,2*t**2+4*t**5,2*t**3+3*t**4+t**6]
        for f in S:
            for g in S:
                assert sum(t**(dist(f,h)+dist(h,g)) for h in S)==c[dist(f,g)]
        val=c[2]**3-c[0]*c[3]**2
        assert sign*val>0
        print('six-permutation polynomial at',t,'=',val)
