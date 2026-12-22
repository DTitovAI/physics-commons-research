"""Cross-checks only. The proof of the uniform bounds uses check.py."""
import math as m
from fractions import Fraction as Q
from check import need
def audit(v,eta,k):
    count=0
    for c in [0.,v-1.e-9,v,v+1.e-9,0.4535,0.4912,0.875,0.9,0.99,0.9999]:
        s=m.sqrt(1-c*c);w=m.sqrt(1-v*v)
        def envelope(x):
            f=m.hypot(s,c*x)
            return max(c*x,f if x<=v*f else s*w*m.sqrt(1-x*x)+v*x)
        h=1/32768
        es=2*h*sum(envelope((i+0.5)*h) for i in range(32768))-1
        angle=m.atan(w/(v*s)) if c<=v else m.atan(s/(c*w))
        da=max(v,c)-1+s*w*angle+s*s*(m.atanh(c*v)/c if c else v)
        need(abs(es-da)<2.e-6,'envelope')
        db=(k if c<=0.875 else 1)*(s*s*m.atanh(c)/c if c else 1)
        t=(1-c)/da/((1-c)/da+(1-c*v)/db)
        for z in [-v,-v/2,0,v]:
            for y in [-1,-0.6,0,0.99,1]:
                for phi in [0,m.pi/3,m.pi/2,m.pi]:
                    corr=z*y+s*m.cos(phi)*m.sqrt((1-z*z)*(1-y*y))
                    tab=[[0.]*3 for _ in range(3)]
                    for i,u in enumerate([1,-1]):
                        for j,r in enumerate([1,-1]):
                            tab[i][j]=eta**2*(1+c*(u*z+r*y)+u*r*corr)/4
                        for dz,price,first in [(z,(1-t)*db,True),(y,t*da,False)]:
                            excess=eta**2*price/2
                            top=eta*(1-eta)*(1+u*c*dz)/2-excess
                            need(top>=-1.e-12,'negative single events')
                            if first:tab[i][2]=excess+top
                            else:tab[2][i]=excess+top
                    tab[2][2]=(1-eta)**2
                    need(min(map(min,tab))>=-1.e-12,'negative probability')
                    need(abs(sum(map(sum,tab))-1)<1.e-12,'mass')
                    for i,u in enumerate([1,-1]):
                        need(abs(sum(tab[i])-eta*(1+c*u*z)/2)<1.e-12,'marginal A')
                        need(abs(sum(row[i] for row in tab)-eta*(1+c*u*y)/2)<1.e-12,'marginal B')
                    count+=1
    return count
n=audit(1/5,2/3,1)+audit(1/3,33/50,7/8)
# The finite-menu bound itself does not support equal splitting at every bias.
c=Q(1,2)
need(Q(3,4)>Q(34,33)*(1-c),'full-sphere budget should fail')
print(n,'tables and 20 direct angular integrals PASS. Full-sphere budget fails at c=1/2 as expected.')
