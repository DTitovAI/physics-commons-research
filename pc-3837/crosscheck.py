"""Event enumeration on the unfolded track. Exact fractions. No rank used in scheduling."""
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
assert __debug__
a,b,marker = Q(7,4),Q(9,4),Q(1,2)


def run(L,pattern):
    C=2*L
    # Cyclic order is increasing label, independently displaced sites.
    offset=[Q((i*i+17*i+3*L)%29,401) for i in range(L)]
    s=[marker+2*i+offset[i]-offset[0] for i in range(L)]
    head=0
    rank_seen=Counter()
    flights=0
    contact_word=[None]*L
    contraction=[Q(1)]*L
    for step in range(4*L):
        assert s[head]==marker
        nxt, far=(head-1)%L,(head-2)%L
        g=(s[head]-s[nxt])%C
        f=(s[nxt]-s[far])%C
        assert a<g<b and a<f<b
        h=[0,1,step%2,((step+1)**3//7)%2][pattern]
        end=min(b,g+f-a) if h else max(a,g+f-b)
        dt=(g+end)/2
        old=C-s[nxt]
        s[nxt]=C+marker-dt
        new=C-s[nxt]
        assert Q(5,4)<min(old,new) and max(old,new)<Q(7,4)
        assert all(not min(old,new)<=u<=max(old,new) for u in s if u<L)
        assert all(a<(s[(i+1)%L]-s[i])%C<b for i in range(L))
        events=[]
        for i,x in enumerate(s):
            for goal,turn in [(L,'cold'),(C,'hot')]:
                if 0<goal-x<=dt:
                    events.append((goal-x,turn,i,-1))
        for i,j in combinations(range(L),2):
            t=(C-s[i]-s[j])/2
            if t<=0:
                t+=L
            if 0<t<=dt:
                x,y=(s[i]+t)%C,(s[j]+t)%C
                assert x+y==C and x!=y
                v,w=(i,j) if x<y else (j,i)
                events.append((t,'meet',v,w))
        assert sum(1 for e in events if e[1]=='hot')==1
        for t,typ,i,j in sorted(events):
            if typ=='meet':
                # Count gaps geometrically, without using the expected rank.
                coord=[(z+t)%C for z in s]
                rank=sum(1 for z in coord if z>coord[j] or z<=coord[i])
                assert 1<=rank<L
                assert a*rank<2*coord[i]<b*rank
                rank_seen[rank]+=1
                for label in [i,j]:
                    if contact_word[label] is not None:
                        contact_word[label].append(rank)
                # Lower bound on the retained deficit in an inverse phase product.
                # Only the positivity pattern is checked here.
                if step<2*L:
                    contraction[i],contraction[j]=(2*contraction[i]+contraction[j])/3,(contraction[i]+2*contraction[j])/3
            else:
                if contact_word[i] is not None:
                    target=list(range(1,L))
                    assert contact_word[i]==(target if typ=='cold' else target[::-1])
                    flights+=1
                contact_word[i]=[]
                if step<2*L:
                    contraction[i]/=2
        s=[(u+dt)%C for u in s]
        head=nxt
    assert max(contraction)<1
    assert set(rank_seen)==set(range(1,L))
    assert flights>=5*L
    return flights,sum(rank_seen.values())


for L in [6,7,8,11,16,23]:
    runs=[run(L,p) for p in range(4)]
    print('L',L,'complete flights',sum(v[0] for v in runs),'meetings',sum(v[1] for v in runs))
print('All four marker patterns passed at every length.')
