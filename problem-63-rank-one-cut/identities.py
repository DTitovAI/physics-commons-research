"""Rebuild both Rayleigh identities directly from contractions using SymPy."""
from itertools import combinations
import sympy as s

a,b,c,d,u,v,w,x,h,p,B=s.symbols("a b c d u v w x h p B")
t=a+b+c+d
j=t*h**2+p
k=t**2*h**3+3*t*h*p-h**2+2*B
L=h-t*p
C=2*(h*L-B)
Y=h*h*L+p*p-2*h*B
assert s.expand(C-h*h-t*h*j+k)==s.expand(Y-j*j+h*k)==0

def elementary(i,tup):
    return sum(s.prod(q) for q in combinations(tup,i))
def f(*tup):
    return 1+h*elementary(2,tup)+j*elementary(3,tup)+k*elementary(4,tup)

# Generate each coefficient using the original edge subsets, including the four free weights.
def sectors(masses,edges):
    values=[0]*4
    for bits in range(1<<len(edges)):
        group=list(range(len(masses)))
        weight=1
        for r,(i0,j0,activity) in enumerate(edges):
            if (bits>>r)&1:
                i,jj=group[i0],group[j0]
                if i==jj:break
                group=[i if q==jj else q for q in group]
                weight*=activity
        else:
            collapsed=[sum(m for m,q in zip(masses,group) if q==index) for index in sorted(set(group))]
            values[bits&3]+=weight*f(*collapsed)
    return values[1]*values[2]-values[0]*values[3]

base=sectors([a,b,c,d],[(0,1,1),(2,3,1),(0,2,u),(0,3,v),(1,2,w),(1,3,x)])
square=((u+a*c*h)*(x+b*d*h)-(v+a*d*h)*(w+b*c*h))**2
gap=a*b*c*d*(C+(a+b)*(c+d)*Y)
for A,E,M,N,y in [(a,c,b,d,u),(a,d,b,c,v),(b,c,a,d,w),(b,d,a,c,x)]:
    gap+=M*N*((L+(M+N)*p+A*E*C+M*N*h*h)*y+L*y*y)
gap+=p*(b*(d*u-c*v)**2+a*(d*w-c*x)**2+d*(b*u-a*w)**2+c*(b*v-a*x)**2)
gap+=u*x*(1+2*h*(a*c+b*d)+u+x)+v*w*(1+2*h*(a*d+b*c)+v+w)
# Sum-of-squares certificate uses C = h^2+t*h*j-k and Y = j^2-h*k.
assert s.expand(base-gap-square)==0
print("Four terminals: all coefficients agree with contraction expansion")
base=sectors([a,b,c],[(0,1,1),(0,2,1),(1,2,u)]).subs(d,0)
gap=b*c*(h-a*p+b*c*h**2)+u*(1+2*b*c*h)+u**2
assert s.expand(base-gap)==0
print("Three terminals: all coefficients agree with contraction expansion")
print("SymPy",s.__version__)
