"""Compile a bounded-memory pivot policy to the proposal #3709 transition format."""
import json

def edge(a,b):
    return tuple(sorted((a,b)))

class Graph:
    def __init__(self,h):
        self.v=[]
        self.e=set()
        self.ops=[]
        self.h=iter(h)
        self.snap={'n':0,'edges':[]}
        self.prev=[]
    def add(self,a,b):
        assert a not in self.v and b not in self.v
        self.v.extend([a,b])
        self.e.add(edge(a,b))
        self.ops.append(['B'])
    def drop(self,X):
        X=set(X)
        assert X<=set(self.v)
        if X:
            self.ops.append(['KEEP',[i for i,x in enumerate(self.v) if x not in X]])
            self.v=[x for x in self.v if x not in X]
            self.e={e for e in self.e if not X.intersection(e)}
    def nb(self,x):
        return {y for y in self.v if edge(x,y) in self.e}
    def lc(self,x):
        a=sorted(self.nb(x))
        self.e^={edge(u,w) for j,u in enumerate(a) for w in a[:j]}
        self.ops.append(['LC',self.v.index(x)])
    def step(self,a,b,tag):
        f=[self.v.index(a),self.v.index(b)]
        z=next(self.h,None)
        if z is None:
            raise Action(dict(self.snap,ops=self.ops,fuse=f),self.prev,(tag,tuple(self.v),a,b))
        N=(self.nb(a)^self.nb(b))-{a,b}
        self.e={e for e in self.e if not {a,b}.intersection(e)}
        self.v.remove(b)
        if z:self.e.update(edge(a,w) for w in N)
        else:self.v.remove(a)
        s=sorted(self.v)
        self.prev=[self.v.index(x) for x in s]
        self.v=s
        self.snap={'n':len(s),'edges':sorted([sorted([s.index(x),s.index(y)]) for x,y in self.e])}
        self.ops=[]
        return z

class Action(Exception):
    pass

def play(history):
    g=Graph(history)
    def leaf(x,i):return x+'_'+str(i)
    def grow(x,size,held=0,offset=0):
        if size==1:
            g.add(x,leaf(x,offset+1))
            return
        # The left and right subtrees are built by independent local restarts.
        left=held or {2:1,4:2,6:4,8:4}[size]
        if not held:grow(x,left,0,offset)
        grow(x+'t',size-left,0,offset+left)
        if g.step(x,x+'t',('grow',x,size,offset,left)):
            for i in range(offset+left+1,offset+size+1):
                u,w=leaf(x+'t',i),leaf(x,i)
                g.v[g.v.index(u)]=w
                g.e.remove(edge(u,x))
                g.e.add(edge(w,x))
        else:
            g.drop([leaf(x if i<=offset+left else x+'t',i) for i in range(offset+1,offset+size+1)])
            grow(x,size,0,offset)
    def square(a,b,c,d):
        grow(a,6)
        grow(b,6)
        grow(d,8)
        m,l=6,8
        while True:
            r=leaf(a,m)
            bridge=g.step(r,leaf(b,m),('bridge',a,m,l))
            m-=1
            if bridge:
                while True:
                    g.add('z','tail')
                    f=leaf(d,l)
                    if g.step(f,'tail',('arm',a,m,l)):break
                    g.drop(['z'])
                    l-=1
                    if l==6:
                        grow(d,8,6)
                        l=8
                if g.step(r,'z',('join',a,m,l)):
                    g.lc(r)
                    g.lc(f)
                    g.lc(r)
                    g.drop([r]+[leaf(x,j) for x in [a,b] for j in range(5,m+1)]+[leaf(d,j) for j in range(7,l)])
                    assert g.nb(f)=={a,b}
                    g.v[g.v.index(f)]=c
                    for x in (a,b):
                        g.e.remove(edge(x,f))
                        g.e.add(edge(x,c))
                    return
            if m==4:
                grow(a,6,4)
                grow(b,6,4)
                m=6
    def seam(x,y,hi,lo):
        for j in range(hi,lo,-1):
            f=leaf(x,j)
            if g.step(f,leaf(y,j),('seam',x,y,j)):
                assert g.nb(f)=={x,y} and y not in g.nb(x)
                g.lc(f)
                g.drop([f]+[leaf(z,i) for z in (x,y) for i in range(lo+1,j)])
                return True
        return False
    while True:
        for a,b,c,d,e,f,h,k in [(1,4,0,5,2,7,3,6),(13,8,12,9,14,11,15,10)]:
            old=set(g.v)
            a,b,c,d,e,f,h,k=map(str,(a,b,c,d,e,f,h,k))
            while True:
                square(a,b,c,d)
                square(e,f,h,k)
                if seam(a,e,4,0) and seam(d,k,6,3):break
                g.drop(set(g.v)-old)
        if all(seam(str(x),str(x+4),4 if x in (4,7) else 3,0) for x in range(4,8)):break
        g.drop(g.v)
    assert len(g.v)==16
    raise Action(dict(g.snap,ops=g.ops,output=[g.v.index(str(i)) for i in range(16)]),g.prev,'out')

def compile_policy():
    states=[]
    keys={}
    queue=[]
    def visit(h):
        try:play(h)
        except Action as exc:
            st,keep,tag=exc.args
            key=(tag,json.dumps(st,sort_keys=True))
            if key not in keys:
                keys[key]=len(states)
                states.append(st)
                if 'fuse' in st:queue.append((st,h))
            return {'to':keys[key],'keep':keep}
    visit([])
    for st,h in queue:
        st['on_success']=visit(h+[True])
        st['on_failure']=visit(h+[False])
    # Move immediate deletions into the incoming keep lists. Coalesce equal
    # actions with equal successor snapshots, retaining one continuation.
    pre=[]
    for s in states:
        v=list(range(s['n']))
        while s['ops'] and s['ops'][0][0]=='KEEP':
            idx=s['ops'].pop(0)[1]
            v=[v[j] for j in idx]
        pre.append(v)
        s['n']=len(v)
        s['edges']=sorted([sorted([v.index(x),v.index(y)]) for x,y in s['edges'] if x in v and y in v])
    colors=[0]*len(states)
    branches=('on_success','on_failure')
    for s in states:
        for b in branches:
            if b not in s:continue
            u=s[b]
            u['keep']=[u['keep'][j] for j in pre[u['to']]]
    while True:
        keys={}
        new=[]
        for s in states:
            k=json.dumps({z:(dict(t,to=colors[t['to']]) if z in branches else t) for z,t in s.items()},sort_keys=True)
            new.append(keys.setdefault(k,len(keys)))
        if new==colors:break
        colors=new
    final=[]
    for s,c in zip(states,colors):
        if c!=len(final):continue
        for b in branches:
            if b in s:s[b]['to']=colors[s[b]['to']]
        final.append(s)
    return {'states':final}

if __name__=='__main__':
    import sys,hashlib
    policy=compile_policy()
    data=json.dumps(policy,separators=(',',':'))+'\n'
    if sys.argv[1:]==['--json']:
        sys.stdout.write(data)
    else:
        print('states',len(policy['states']))
        print('SHA256 of --json output',hashlib.sha256(data.encode()).hexdigest())
