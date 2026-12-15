from base import *
import time,random,json
def swap(n,c):
    def sw(s):return s if s%2==0 else (1<<n)-s-1+1
    return {sw(s):a for s,a in c.items()}
def dual(n,c):
    c=swap(n,c)
    # equality weights for stars
    M=1<<n
    t=time.time()
    q=delta(n,c)
    mask=sum(1<<i for i in q)
    piv={}
    stars=[]
    def add(row,w):
        row&=mask
        while row:
            i=row.bit_length()-1
            if not i in piv:
                piv[i]=row
                stars.append(w[n:]+w[1:n]+w[:1])
                return 1
            row^=piv[i]
        return 0
    full=(1<<M)-1
    ups=[full//((1<<(1<<i))+1) for i in range(n)]
    def poly(m):
        for i,z in enumerate(ups):
            m^=(m&z)<<(1<<i)
        return m
    def odd(w):
        W=sum(w)
        u=(1<<(8*M))-1
        units=u//255
        val=sum(v*(units//((1<<(8<<i))+1)<<(8<<i)) for i,v in enumerate(w[:-1]) if v)
        carry=(val+units*(127-W//2))&(units<<7)
        return poly(int.from_bytes(np.packbits(np.frombuffer(carry.to_bytes(M,'little'),np.uint8),bitorder='little').tobytes(),'little'))
    def output(tag):
        print(n,tag,'remaining',len(q)-len(piv)-1,'time',round(time.time()-t,3),flush=True)
    for s in range(1,M):
        if mask>>s&1:continue
        w=[s>>j&1 for j in range(n)]+[max(1,s.bit_count()-1)]
        stars.append(w[n:]+w[1:n]+w[:1])
    coef=[(a,b) for a,b in c.items()]
    for p in range(n):
        rest=(M-1)^(1<<p)
        masks=[(i if not i>>p&1 else (2*M-1)^i,v) for i,v in coef]
        v=1<<p;isub=[1]
        for j in range(n):
            isub+=[x|x<<(1<<j) for x in isub]
        for S in range(1,M):
            if S>>p&1:continue
            for co in (0,1):
                k=S.bit_count()+co
                if k<2:continue
                u=S+M*co
                if sum(b for a,b in masks if u&a==u):continue
                z=(isub[S]<<v)^(0 if co else ((1<<S)+(1<<(S+v))))
                w=[u>>j&1 for j in range(n+1)]
                w[p]=k-1
                add(z,w)
        output('main'+str(p))
    return stars,piv,q,add,odd,output,c
if __name__=='__main__':
 for n in [6,8,10,12,14]:
    stars,piv,q,add,odd,output,c=dual(n,family(n))
