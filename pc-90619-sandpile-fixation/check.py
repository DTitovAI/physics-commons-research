"""Finite checks for the renewal calculation and the ray construction."""
from fractions import Fraction as Q
from random import Random
from collections import defaultdict

def p(c):
    return (1-(-Q(1,3))**c)/4

def enumeration(n):
    # Enumerate every string of positive left increments up to passing n.
    # Multiply by 3**(n+1) so even paths of different lengths use integers.
    den=3**(n+1)
    choices=[(c,b) for c in range(n+1) for b in range(2,n+1-c,2)]
    miss=[0]*(n+1)
    joint=defaultdict(int)
    two=defaultdict(int)
    totals=[0]
    def walk(y,path,weight):
        if y>n:
            totals[0]+=weight
            for c in range(n+1):
                if c not in path:
                    miss[c]+=weight
            for c,b in choices:
                if c not in path and c+b not in path:
                    joint[c,b]+=weight
                # Count a guaranteed split with no help from RR.
                if c in path and c+b in path and path[c+b]>path[c]:
                    two[c,b]+=weight
            return
        for step in (1,2):
            path[y+step]=path[y]+(2-step)
            walk(y+step,path,weight//3*(3-step))
            del path[y+step]
    walk(0,{0:0},den)
    assert totals[0]==den
    for c,num in enumerate(miss):
        assert Q(num,den)==p(c)
    for c,b in choices:
        assert Q(joint[c,b],den)==p(c)*p(b-1)
        prob=Q(two[c,b],den)
        assert prob==(1-p(c))*(1-p(b)-Q(1,3)**(b//2))
        assert prob>=(1-p(c))*Q(4,9)
    return len(choices)

def ray(loads,gen):
    # Variable h here counts pairs. Generate a fresh real paired stack per row.
    F=0
    paths=[[(0,0,0)]]
    heights=[]
    double=0
    for z in loads:
        caps=[a[-1][2]+1-z-F for a in paths]
        assert min(caps)>=0
        h=l=r=0
        options=defaultdict(list)
        while l<=max(caps):
            options[l].append((h,l,r))
            x=gen.randrange(2)+gen.randrange(2)
            l+=x
            r+=2-x
            h+=1
        d=int(not any(options[c] for c in caps))
        ext={}
        for a,c in zip(paths,caps):
            for t in options[c-d]:
                assert a[-1][2]-t[1]==F+z-1+d
                ext[t[2]]=a+[t]
        assert ext and len({x%2 for x in ext})==1
        paths=[ext[min(ext)]]
        if len(ext)>1:
            paths.append(ext[max(ext)])
            double+=1
        F+=z-1+d
        heights.append(1-d)
    for a in paths:
        for i,z in enumerate(loads):
            left=a[i-1][2] if i else 0
            assert z+left+a[i+1][1]-2*a[i][0]==heights[i]
    return double

if __name__=='__main__':
    assert __debug__
    print('paired target checks through level 16:',enumeration(16))
    a=Q(2,9)
    assert Q(1,4)-a/4==Q(1,12)+a/2==Q(7,36)
    print('compensated loss bound:',Q(7,36),'density:',1-Q(7,36))
    gen=Random(90619)
    total=0
    for _ in range(40):
        # Loads are chosen for a deterministic stress test with a safe buffer.
        total+=ray([0]*40+[gen.randrange(3) for _ in range(30)],gen)
    assert total>0
    print('verified finite ray steps:',40*70,'double histories:',total)
    print('finite checks passed')
