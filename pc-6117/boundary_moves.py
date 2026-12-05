"""Boundary witnesses and an explicit collar around a staggered triangular matching."""
from itertools import combinations,product
import json

dirs=[(1,0),(0,1),(1,1),(-1,0),(0,-1),(-1,-1)]
period=[[5,1],[2,4],[1,5],[4,2]]


def graph(w,h):
    pts=list(product(range(w),range(h)))
    verts=set(pts)
    neighbors={p:{(p[0]+dx,p[1]+dy) for dx,dy in dirs if (p[0]+dx,p[1]+dy) in verts} for p in pts}
    edges=[(p,q) for p in pts for q in sorted(neighbors[p]) if p<q]
    idx={e:i for i,e in enumerate(edges)}
    def edge(i,j):return idx[tuple(sorted([i,j]))]
    # Each key is a pair of opposite edges of an actual simple four-cycle.
    opposite=set()
    for i,(a,b) in enumerate(edges):
        for c in neighbors[b]-{a}:
            for d in (neighbors[c]&neighbors[a])-{b}:
                opposite.add(tuple(sorted((i,edge(c,d)))))
    return pts,neighbors,edges,idx,opposite


def edge_patch(w,h):
    pts,nb,edges,indices,opposite=graph(w,h)
    vi={p:i for i,p in enumerate(pts)}
    inc=[sum(1<<indices[tuple(sorted((p,q)))] for q in nb[p]) for p in pts]
    cut=[inc[vi[a]]|inc[vi[b]] for a,b in edges]
    for i,j in opposite:
        cut[i]|=1<<j;cut[j]|=1<<i
    covers=[(1<<vi[a])|(1<<vi[b]) for a,b in edges]
    mandatory=sum(1<<i for i,(x,y) in enumerate(pts) if x<w-1 and 0<y<h-1)
    nodes=0
    def exists(left,available):
        nonlocal nodes
        nodes+=1
        if not left:return True
        choices=min((available&inc[i] for i in range(len(pts)) if left>>i&1),key=int.bit_count)
        while choices:
            one=choices&-choices;choices^=one;i=one.bit_length()-1
            if exists(left&~covers[i],available&~cut[i]):return True
        return False
    frozen=exists(mandatory,(1<<len(edges))-1)
    return {'depth':w,'along_edge':h,'possible_without_a_flippable_rhombus':frozen,'search_nodes':nodes}


def staggered_neighbor(p):
    x,y=p;dx,dy=dirs[period[y%4][x%2]]
    return x+dx,y+dy


def collar_edges(w,h,holes):
    """Pair prescribed inner-boundary monomers to alternating sites of the outer ring."""
    ring=([(x,0) for x in range(w)]+[(w-1,y) for y in range(1,h)]+
          [(x,h-1) for x in range(w-2,-1,-1)]+[(0,y) for y in range(h-2,0,-1)])
    place={v:i for i,v in enumerate(ring)}
    by_side=[]
    for x,y in holes:
        if y==1: pair=[(x-1,0),(x,0)]
        elif x==w-2 and y!=h-2: pair=[(w-1,y),(w-1,y+1)]
        elif y==h-2:pair=[(x+1,h-1),(x,h-1)]
        elif x==1:pair=[(0,y),(0,y-1)]
        else:raise ValueError('hole is not on the inner boundary')
        a,b=map(place.get,pair)
        assert (b-a)%len(ring)==1
        by_side.append((a,b,(x,y)))
    by_side.sort()
    assert len(holes)%2==0
    result=[];selected=[]
    for i,(a,b,p) in enumerate(by_side):
        pos=a if a%2==i%2 else b
        selected.append(pos);result.append(tuple(sorted([p,ring[pos]])))
    if selected:
        assert len(set(selected))==len(selected)
        for i,s in enumerate(selected):
            dist=(selected[(i+1)%len(selected)]-s)%len(ring)
            assert dist%2==1
            for j in range(1,dist,2):
                result.append(tuple(sorted([ring[(s+j)%len(ring)],ring[(s+j+1)%len(ring)]])))
    else:
        result.extend(tuple(sorted([a,b])) for a,b in zip(ring[::2],ring[1::2]))
    return result


def capped_example(w,h):
    pts,_,edges,idx,opp=graph(w,h)
    core={(x,y) for x,y in pts if 0<x<w-1 and 0<y<h-1}
    kept={tuple(sorted([p,staggered_neighbor(p)])) for p in core if staggered_neighbor(p) in core}
    unmatched=core-{v for e in kept for v in e}
    d=kept|set(collar_edges(w,h,unmatched))
    assert len(d)*2==w*h and {v for e in d for v in e}==set(pts)
    matched={idx[e] for e in d};active=[(i,j) for i,j in opp if i in matched and j in matched]
    assert all(set(edges[i]+edges[j])-core for i,j in active)
    assert len(active)<=24*(w+h-2)
    return len(active)


def verify():
    for x,y in product(range(-2,6),range(-2,10)):
        p=(x,y)
        assert staggered_neighbor(staggered_neighbor(p))==p
        for a,b in combinations(dirs[:3],2):
            q=(x+a[0],y+a[1]);r=(x+b[0],y+b[1]);s=(q[0]+b[0],q[1]+b[1])
            assert not (staggered_neighbor(p)==q and staggered_neighbor(r)==s)
            assert not (staggered_neighbor(p)==r and staggered_neighbor(q)==s)
    patch=[edge_patch(3,8),edge_patch(6,7)]
    assert not any(i['possible_without_a_flippable_rhombus'] for i in patch)
    checks=0
    for w,h in [(4,4),(4,5),(5,5),(6,5)]:
        inner=[(x,y) for x in range(1,w-1) for y in range(1,h-1) if x in (1,w-2) or y in (1,h-2)]
        for count in range(0,len(inner)+1,2):
            for holes in combinations(inner,count):
                e=collar_edges(w,h,holes)
                used=[p for ed in e for p in ed]
                assert len(used)==len(set(used))==2*(w+h-2)+count
                assert set(holes)<=set(used)
                assert all((b[0]-a[0],b[1]-a[1]) in dirs for a,b in e)
                checks+=1
    return {'edge_patches':patch,'finite_ring_checks':checks,'frozen_bulk_period':[2,4],
            'explicit_open_box_degrees':{f'{w}x{h}':capped_example(w,h) for w,h in
                                       [(10,10),(11,12),(21,20),(40,36),(80,70)]}}

if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
