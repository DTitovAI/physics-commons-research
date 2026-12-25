"""Integer checks for the universal stacking construction. All weights times 48."""
from collections import defaultdict
from itertools import product

T=((0,0),(1,0),(0,1))
D=((1,0),(0,1),(-1,1))
# Rows indexed by (layer, y, x). K=0, S=1.
# Three in-plane weights followed, for K, by three outgoing weights.
# Zero means that the corresponding neighbor is absent or outside the row band.
TABLE={
 (0,-2,0):(8,9,9,42,0,0),
 (0,-2,1):(13,9,9,0,42,0),
 (0,-1,0):(6,6,6,21,21,12),
 (0,-1,1):(6,6,6,9,9,0),
 (0, 0,0):(6,6,6,18,6,12),
 (0, 0,1):(12,6,6,6,18,12),
 (0, 1,0):(6,6,6,18,18,18),
 (0, 1,1):(6,6,6,6,6,6),
 (0, 2,0):(6,0,0,24,0,18),
 (0, 2,1):(26,0,0,0,24,18),
 (1,-2,0):(0,10,10),
 (1,-1,0):(17,6,6),
 (1,-1,1):(6,6,6),
 (1, 0,0):(6,6,6),
 (1, 0,1):(6,6,6),
 (1, 1,0):(8,8,0),
 (1, 1,1):(6,0,8),
 (1, 2,0):(0,0,0),
}

def base(z,x,y):
    return (x%2,y%2) in (T if z==0 else T[:1])

def label(z,x,y):
    return T.index(((x+z)%2,(y+z)%2))

def calculate(mode,L=12):
    def wrap(z,x,y):
        return z,x%2,(y+L//2)%L-L//2
    def occ(z,x,y):
        return (base(z,x,y) or mode=='full' or (mode=='mix' and z==1)
                or (mode=='strip' and abs(y)<=1))
    nodes=[p for p in product(range(2),range(2),range(-L//2,L//2)) if occ(*p)]
    force=defaultdict(int)
    load=defaultdict(int)
    totals=defaultdict(int)
    ne=0
    for u in nodes:
        z,x,y=u
        for cut in range(2-z):
            for j,(a,b) in enumerate(T if cut else D):
                dx,dy=(-a,-b) if cut else (a,b)
                v=wrap(z+cut,x+dx,y+dy)
                patch=mode=='strip' and abs(y)<=2 and abs(v[2])<=2
                if patch:
                    weight=TABLE[z,y,x][3*cut+j]
                    assert (weight!=0)==occ(*v)
                if not occ(*v):
                    continue
                if not patch:
                    if mode=='full':
                        weight=12 if cut else 6
                    elif cut:
                        weight=(12 if base(*v) else 18) if mode=='mix' else 48
                    elif mode=='mix' and z and (base(*u) or base(*v)):
                        weight=6
                    else:
                        i1,i2=label(*u),label(*v)
                        eps=1 if (a,b)==(T[i2][0]-T[i1][0],T[i2][1]-T[i1][1]) else -1
                        assert (a,b)==(eps*(T[i2][0]-T[i1][0]),eps*(T[i2][1]-T[i1][1]))
                        weight=((6-3*eps if z else 12+eps) if mode=='mix' else 24-8*eps)
                assert weight>0
                ne+=1
                for w,sgn in [(u,1),(v,-1)]:
                    force[w,0]+=sgn*weight*(3*dx+cut)
                    force[w,1]+=sgn*weight*(3*dy+cut)
                    if cut:
                        load[w]+=weight
                totals[cut,j]+=weight
    assert all(x==0 for x in force.values())
    assert len(totals)==6 and set(totals.values())=={24*L}
    for u in nodes:
        z,x,y=u
        assert load[u]>0 and load[u]==load[wrap(z,-x,-y)]
        if mode!='strip':
            target=36 if mode=='full' or (mode=='mix' and z==1) else (144 if z else 48)
            assert load[u]==target
    print(mode,L,len(nodes),ne,sorted(set(load.values())))
    return load

def main():
    if not __debug__:
        raise SystemExit("Run without optimization")
    for s in ('base','mix','full'):
        calculate(s)
    for L in (10,12,14,60):
        calculate('strip',L)
    print("all lateral forces, crossing loads, edge signs and six stress totals verified")
    for L in (60,120,240):
        layers=[]
        for z in (0,1):
            layers.append(sum(base(z,x,y) or min(x,L-x,y,L-y)<=1
                              for x,y in product(range(L),repeat=2)))
        n=(L//2-1)*layers[0]+(L//2-2)*layers[1]+3*L*L
        assert L**3<2*n and 3*n<2*L**3
        print("L=H, occupied, available",L,n,L**3)
if __name__=='__main__':
    main()
