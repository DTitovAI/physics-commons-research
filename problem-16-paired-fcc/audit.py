"""A small independent rigidity and physical stress audit. No dependencies."""
from verify import *
def test(m,stack):
    points=[x for x in product(range(2*m),repeat=3) if (occupied(x,m) if stack else base(x))]
    ids={x:i for i,x in enumerate(points)}
    v=3*(len(points)-1)
    mod=1009
    pivots={}
    stress=[[0]*3 for i in range(3)]
    for x,i in ids.items():
        for d in D:
            y=plus(x,d)
            z=tuple(a%(2*m) for a in y)
            if z not in ids:continue
            w=sum(one(x,y,j,m) for j in range(3)) if stack else 1
            if not w:continue
            u=cart(d)
            # Periodic part plus six symmetric physical strain coordinates.
            row={}
            for site,sign in ((i,-1),(ids[z],1)):
                if site:
                    for k,t in enumerate(u):
                        if t:row[3*(site-1)+k]=sign*t
            for r,t in enumerate([u[0]**2,u[1]**2,u[2]**2,2*u[0]*u[1],2*u[1]*u[2],2*u[2]*u[0]]):
                if t:row[v+r]=t
            for a,b in product(range(3),repeat=2):
                stress[a][b]+=w*u[a]*u[b]
            while row:
                first=min(row)
                coef=row[first]
                if first not in pivots:
                    zinv=pow(coef,-1,mod)
                    pivots[first]={k:e*zinv%mod for k,e in row.items()}
                    break
                for k,e in pivots[first].items():
                    a=(row.get(k,0)-coef*e)%mod
                    if a:row[k]=a
                    else:row.pop(k,None)
    assert all(stress[a][b]==stress[0][0]*(a==b) for a,b in product(range(3),repeat=2))
    print('stack',stack,'n',len(points),'rank modulo',mod,len(pivots),'columns',v+6,'isotropic coefficient',stress[0][0])
    if stack:assert len(pivots)==v+6
    else:assert len(pivots)<v+6
for b in (False,True):test(3,b)
