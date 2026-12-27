"""Integer angular grids. Check cyclic order, wrap and record increments."""
from itertools import combinations

for k in range(3,7):
    kept, wraps, jumps, max_jump = 0,0,0,0
    for Q in (13,17,19,23):
        for t in combinations(range(1,Q),k-1):
            a = (0,)+t+(Q,)
            old = [y-x for x,y in zip(a,a[1:])]
            for M in (2,3,4,5,7):
                new = [(M*w)%Q for w in old]
                if not all(new) or sum(new)!=Q:
                    continue
                kept += 1
                # Compare against direct shifted endpoints.
                p = [(M*i)%Q for i in a]
                assert p[:-1]==sorted(set(p[:-1]))
                assert new==[(y-x)%Q for x,y in zip(p,p[1:])]
                for w,v in zip(old,new):
                    if M*w<Q:
                        assert M*w==v
                    else:
                        wraps += 1
                        # In units 1/(2 M Q) the gap from 0 to w ends at
                        # 2 M w. Points 1 and 1+2Q have equal shifted angle.
                        assert 0<1<1+2*Q<2*M*w
                        assert (M*(1+2*Q)-M)%(2*M*Q)==0
                for b in range(1,(Q-1)//k+1):
                    r = sum(w<b for w in old)
                    q = sum(w<b for w in new)
                    if q<=r:
                        continue
                    jumps += 1
                    max_jump = max(max_jump,q-r)
                    births = [i for i in range(k) if new[i]<b<=old[i]]
                    assert len(births)>=q-r
                    assert all(M*old[i]>Q for i in births)
    assert kept and wraps and jumps
    print("k",k,"order-preserving",kept,"wrapped gaps",wraps,"increases",jumps,"max increase",max_jump)
# An endpoint collision would break the gap rule.
assert (4*3)%12==0
print("Collision control excluded as required.")
