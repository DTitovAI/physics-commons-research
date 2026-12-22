"""Redundant checks. Run beside verify.py, with assertions enabled."""
from verify import N,I,prune,images,frob,disc,table,D,K,bonus,L
# Use the unsymmetrized integer product for the same similarity metric.
def alt(y,x,z):
    a,b,c,d=1,0,0,1
    for t in (y,x,z):
        a,b,c,d=-20*t*a+3*N*c,-20*t*b+3*N*d,10*N*a,10*N*b
    # scaled by (10N)^3, reweight off-diagonal entries
    v=30*(a*a+d*d)+100*b*b+9*c*c
    assert v==30000*frob(y,x,z)
def check():
    g=prune()
    assert all(x<=y for x,y in zip(table,table[1:]))
    for i in I:
        # Independent quadratic minimum on the closed cell
        p=max(20*i,min(20*i+20,-7*N))
        q=p*p+14*p*N-560*N*N
        cost=L+K*q//(400*N*N)
        if i*10<7*N or (i+1)*25>27*N:cost-=bonus
        assert disc[i]==cost
    nodes=set(g)
    for (i,j),out in g.items():
        lo=14*N*N+3*N*j-10*max(i*i,(i+1)**2)
        hi=14*N*N+3*N*(j+1)-10*min(i*i,(i+1)**2)
        r=images(i,j)
        assert 10*N*r.start<lo<=10*N*(r.start+1)
        assert 10*N*(r.stop-1)<=hi<10*N*r.stop
        assert set(out)=={z for z in r if (z,i) in nodes}
        for z in out:
            for k in range(8):
                alt(j+(k&1),i+((k>>1)&1),z+(k>>2))
    # Enumerate the full grid and propagate upper bounds for past depth
    # independently. A true trajectory in S must eventually reach nodes.
    state={(i,j) for i in I for j in I if max(i+1,j+1)*25>=-39*N}
    for n in range(62):
        if state<=nodes:break
        nxt=set()
        for i,j in state:
            w=14*N*N+3*N*j
            a=w-10*max(i*i,(i+1)**2)
            b=w+3*N-10*min(i*i,(i+1)**2)
            for z in range(-(-a//(10*N))-1,b//(10*N)+1):
                if (z,i) in state:nxt.add((z,i))
        state=nxt
    assert state<=nodes
    print('PASS  redundant checks, grid enters retained nodes in',n,'rounds')
if __name__=='__main__':check()
