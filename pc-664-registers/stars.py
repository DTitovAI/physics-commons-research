"""Separate check on every possible radius-three head neighbourhood.
No traversal of a global orbit. Enumerate a superset of reachable windows.
"""
from model import alphabet,markers,heads,rules,after,defects
from collections import Counter
from itertools import product

def check():
    # The exterior of a replaced subword never lies farther than 3 from the head.
    allowed={x:set(y) for x,y in after.items()}
    allowed['E'].add('S')
    unheaded=sorted(set(alphabet)-set(heads))
    forward={};reverse={}
    for v in heads:forward[v]=[];reverse[v]=[]
    for j,(a,b,_) in enumerate(rules):
        for table,p,q in [(forward,a,b),(reverse,b,a)]:
            pos,=[l for l,x in enumerate(p) if x in heads]
            table[p[pos]].append((j,p,q,3-pos))
    def arms(v,left):
        current=[(v,)]
        for _ in range(3):
            if left:current=[(u,)+w for w in current for u in unheaded if w[0] in allowed[u]]
            else:current=[w+(u,) for w in current for u in unheaded if u in allowed[w[-1]]]
        return [v[:-1] if left else v[1:] for v in current]
    def closable(s):
        # A real ring has a directed walk from the last to the first letter
        # with no additional head and no repeated delimiter.
        initial=(s[-1],s.count('S'),s.count('E'))
        todo=[initial]
        seen={initial}
        while todo:
            u,i,j=todo.pop()
            if i==j==1 and s[0] in allowed[u]:return True
            for y in allowed[u]:
                if y in heads:continue
                k=(y,i+int(y=='S'),j+int(y=='E'))
                if k not in seen and k[1]<=1 and k[2]<=1:todo.append(k);seen.add(k)
        return False
    skipped=0
    n=0; misses=[]; used1=Counter();used2=Counter()
    for v in heads:
        for a,b in product(arms(v,True),arms(v,False)):
            s=a+(v,)+b
            if any(s.count(t)>1 for t in markers):continue
            if not closable(s):
                skipped+=1
                continue
            n+=1
            for table,used in [(forward,used1),(reverse,used2)]:
                choices=[]
                for j,p,q,i in table[v]:
                    if s[i:i+len(p)]!=p:continue
                    t=s[:i]+q+s[i+len(p):]
                    if defects(t)==defects(s):choices.append(j);used[j]+=1
                if len(choices)!=1:misses.append((s,choices))
    print('without a completion',skipped)
    print('tested windows',n,'exceptional windows',len(misses))
    print('distinct in/out rules',len(used2),len(used1))
    assert not misses,misses[:4]
    assert len(used2)==len(used1)==len(rules)
if __name__=='__main__':
    assert __debug__
    check()
