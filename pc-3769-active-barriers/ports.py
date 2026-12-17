"""Independent stress tests for the variable-spacing extension."""
from graph import *
from itertools import product

def sites(x):
    return {j for j in range(x.bit_length()) if x>>j&1}

def elementary(a,b):
    old=sorted(sites(a)-sites(b))
    new=sorted(sites(b)-sites(a))
    return len(old)==len(new)==2 and abs(old[0]-new[0])==1 and sum(old)==sum(new)

def closure(sp):
    p=[0]
    for r in sp:p.append(p[-1]+r)
    L=p[-1]+1
    q=[sum(1<<v for v in p)]
    seen=set(q)
    for x in q:
        for y,*_ in neighbors(x,L):
            if y not in seen:
                q.append(y)
                seen.add(y)
    return p,seen

if __name__=='__main__':
    num=0
    for words in blocks.values():
        for a,b in zip(sorted(words),sorted(words)[1:]):
            assert elementary(a,b)
            num+=1
    print("elementary links spanning the window sectors",num)
    cases=0
    examined=0
    active=0
    for gaps in range(3,8):
        for sp in product((4,5),repeat=gaps):
            for j in range(1,gaps-1):
                if sp[j-1:j+2]!=(5,5,5):continue
                p,whole=closure(sp)
                _,left=closure(sp[:j])
                _,right=closure(sp[j+1:])
                expected=set()
                for u in left:
                    for v in right:
                        x=u+(v<<p[j+1])
                        expected.add(x)
                        if x>>p[j]&1 and x>>p[j+1]&1:
                            for a in (1,2):
                                expected.add(x-(1<<p[j])-(1<<p[j+1])+
                                             (1<<(p[j]+a))+(1<<(p[j+1]-a)))
                                active+=1
                assert expected==whole
                for x in whole:
                    assert min(code(p,x))>=0
                examined+=len(whole)
                cases+=1
    print('port decompositions',cases,'total words with multiplicity',examined,
          'active words with multiplicity',active)

if __name__=='__main__':
    from check import W, refl
    from stress import signature, action
    sp=(5,5,5,4,5,4,5,5,5)
    p,whole=closure(sp)
    L=p[-1]+1
    def Q(x):
        a=code(p,x)
        if a[2] or a[6]:return {}
        t=x>>p[3]&16383
        if t not in W or t==refl(t):return {}
        return {x:1,x^((t^refl(t))<<p[3]):-1}
    tr=0
    for x in whole:
        tr+=Q(x).get(x,0)
        c=Counter()
        for y,k in Q(x).items():
            for u,h in action(y,L,signature).items():c[u]+=k*h
        for (y,g),h in action(x,L,signature).items():
            for z,k in Q(y).items():c[z,g]-=k*h
        assert not any(c.values())
    assert tr==2*8*len(closure((5,5))[1])**2
    print('guarded chamber exact symbolic commutation, mark rank, dimension',tr//2,len(whole))
