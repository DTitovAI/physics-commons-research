"""Finite diagnostics for the character test and reflecting paths."""
from itertools import product, permutations, combinations
from math import gcd, lcm, comb, prod


if not __debug__:
    raise RuntimeError("Assertions required")

def primes(h):
    return [p for p in range(2,h+1) if h%p==0 and all(p%j for j in range(2,p))]

def part(n,p):
    x=1
    while n%p==0:
        x*=p
        n//=p
    return x

def bez(a,b):
    if not b:
        return 1,0
    u,v=bez(b,a%b)
    return v,u-a//b*v

def scalar(h,p):
    return gcd(h,*(comb(h,part(h,l)) for l in primes(h) if l!=p))

def table(sizes,order,rows,h):
    total=sum(sizes)
    def coefficient(row,v):
        t=sum(a*b*c for a,b,c in zip(sizes,row,v))
        assert t%total==0
        return t//total
    def recover(v):
        mult=[coefficient(row,v) for row in rows]
        assert [sum(z*x for z,x in zip(mult,c)) for c in zip(*rows)]==list(v)
        return mult
    for i,u in enumerate(rows):
        assert recover(u)[i]==1
    ps=primes(h)
    d=[prod(scalar(h,p) for p in ps if p!=l) for l in ps]
    a=d[0]
    coeff=[1]
    for b in d[1:]:
        x,y=bez(a,b)
        coeff=[t*x for t in coeff]+[y]
        a=gcd(a,b)
    assert a==sum(x*y for x,y in zip(coeff,d))==1
    count=0
    for n in range(1,2*h+1):
        bad={p:[part(f,p)>part(n,p) for f in order] for p in ps}
        for p in ps:
            recover([scalar(h,p)*int(b) for b in bad[p]])
        # Integer test vectors, including unscaled differences when admissible.
        seed=[sum((i%7-3)*x for i,x in enumerate(col)) for col in zip(*rows)]
        vectors=[[h*x*int(n%f!=0) for f,x in zip(order,seed)]]
        for a in rows[1:]:
            v=[u-a[0] for u in a]
            if all(n%f or x==0 for f,x in zip(order,v)):
                vectors.append(v)
        for v in vectors:
            recover(v)
            pieces={p:[0]*len(v) for p in ps}
            for l,z,b in zip(ps,d,coeff):
                w=[x*z for x in v]
                for p in [j for j in ps if j!=l]+[l]:
                    tmp=[x*int(y) for x,y in zip(w,bad[p])]
                    recover(tmp)
                    w=[x-y for x,y in zip(w,tmp)]
                    pieces[p]=[x+b*y for x,y in zip(pieces[p],tmp)]
                assert not any(w)
            assert [sum(x) for x in zip(*pieces.values())]==v
            for p,z in pieces.items():
                m=recover(z)
                assert sum(c*r[0] for c,r in zip(m,rows))==0
                for f,x in zip(order,z):
                    if x:
                        assert all(c%f for c in range(1,h+1) if c%(p*part(n,p)))
            count+=1
    return count

S3=([1,3,2],[1,2,3],[[1,1,1],[1,-1,1],[2,0,-1]])
S4=([1,6,3,8,6],[1,2,2,3,4],[[1,1,1,1,1],[1,-1,1,1,-1],
    [3,1,-1,0,-1],[3,-1,-1,0,1],[2,0,2,-1,0]])

def sign(seq):
    return (-1)**sum(x>y for x,y in combinations(seq,2))

def exterior():
    # Direct signed fixed-subset sums on two copies of the regular S3-set.
    group=list(permutations(range(3)))
    for g in group:
        action=[group.index(tuple(g[i] for i in v)) for v in group]
        f=1
        x=action[0]
        while x:
            x=action[x]
            f+=1
        a=action+[x+6 for x in action]
        for n in range(13):
            trace=0
            for s in combinations(range(12),n):
                y=[a[i] for i in s]
                if sorted(y)==list(s):
                    trace+=sign(y)
            formula=0 if n%f else (-1)**((f+1)*(n//f))*comb(12//f,n//f)
            assert trace==formula
            assert ((0 if f==2 else -3 if f==3 else 0)*trace==0)==(f!=3 or n%3!=0)
    print("S3 signed exterior traces",len(group)*13)

# D4 elements are r^a s^b acting on the square.
G=list(product(range(4),range(2)))
def mul(g,h):
    return (g[0]+(-1)**g[1]*h[0])%4,(g[1]+h[1])%2
def inv(g):
    return (-(-1)**g[1]*g[0])%4,g[1]
def rep(g,i):
    # Signed permutation V(g) applied to the i-th coordinate.
    z=(g[0]+(-1)**g[1]*i)%4
    return z%2,z//2

def mirror():
    # A: V tensor Reg -> (1+1) tensor Reg sends (i,g) to (V(g^-1)i,g).
    for k,g,i in product(G,G,range(2)):
        j,u=rep(k,i)
        r,v=rep(inv(mul(k,g)),j)
        assert (r,(u+v)%2)==rep(inv(g),i)
    # One or two occupied singleton mirrors, fixed basis spectator labels.
    # e^(i*pi/8) per reflection. Track exponents in units pi/8.
    cycles=singular=0
    for L in range(2,9):
        for y in range(L):
            for g,h in product(G,G):
                spec={0:g,y:h}
                seen=set()
                for start in product(range(L),range(2),range(2)):
                    if start in seen:
                        continue
                    x,b,i=start
                    power=twist=hits=length=0
                    while (x,b,i) not in seen:
                        seen.add((x,b,i))
                        length+=1
                        if x in spec:
                            z=spec[x]
                            i,sg=rep(inv(z) if not b else z,i)
                            power+=1+8*(sg+b)
                            hits+=1
                            b=1-b
                        dx=1-2*b
                        twist+=(x+dx)//L
                        x=(x+dx)%L
                    assert (x,b,i)==start and twist==0 and length%2==0
                    assert hits in (2,4) and power%16!=0
                    singular+=int((power-hits)%16==0)
                    cycles+=1
                assert len(seen)==4*L
    assert singular>0
    print("D4 intertwining identities",2*len(G)**2,"signed cycles",cycles,
          "zero-phase singular cycles",singular)

if __name__=="__main__":
    for h in range(2,361):
        for p in primes(h):
            a=scalar(h,p)
            assert part(a,p)==a
    print("indicator gcd verified for h=2..360")
    exterior()
    for s,o,r in [S3,S4]:
        print("order",sum(s),"decompositions",table(s,o,r,sum(s)))
    s=[u*v for u,v in product(S3[0],S4[0])]
    r=[[a*b for a,b in product(x,y)] for x,y in product(S3[2],S4[2])]
    for h in (24,144):
        o=[b if h==24 else lcm(a,b) for a,b in product(S3[1],S4[1])]
        print("S3 x S4 quotient",h,"decompositions",table(s,o,r,h))
    mirror()
