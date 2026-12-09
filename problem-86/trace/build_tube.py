"""Produce rational candidate polynomials. Existence is checked separately, exactly."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import json,sys
getcontext().prec=92
pieces,degree=(map(int,sys.argv[1:3]) if len(sys.argv)>=3 else (69,16))
scale=10**38
wc=D(37)/40; last=D(69)/40; step=last/pieces
end_a=end_s=scale
cells=[]
def mul(a,b,n):
    return [sum((a[k]*b[i-k] for k in range(i+1)),D(0)) for i in range(n+1)]
def div(a,b,n):
    y=[]
    for i in range(n+1):
        y.append((a[i]-sum((b[k]*y[i-k] for k in range(1,i+1)),D(0)))/b[0])
    return y
def one_minus(a):
    return [1-a[0]]+[-x for x in a[1:]]
def moments(s,n):
    w=[wc*v for v in mul(s,s,n)]
    b=one_minus(w)
    den=mul(b,b,n)
    density=div([(1-wc)**2*v for v in s],den,n)
    return w,b,density
def quant(x):return int(round(x*scale))
for i in range(pieces):
    z0=i*step
    ai=[end_a];si=[end_s]
    for n in range(degree):
        a=[D(x)/scale for x in ai];s=[D(x)/scale for x in si]
        w,b,dens=moments(s,n)
        v=mul(w,dens,n)
        geom=one_minus([2*(z0*a[k]+(step*a[k-1] if k else 0)) for k in range(n+1)])
        den=[2*wc*v for v in mul(s,geom,n)]
        num=mul(b,[a[k]+v[k] for k in range(n+1)],n)
        si.append(quant(-step*div(num,den,n)[n]/(n+1)))
        if i==0:
            dens_next=moments([D(x)/scale for x in si],n+1)[2][-1]
            ai.append(quant(3*dens_next/(2*n+5)))
        else:
            ai.append(quant(step*(3*dens[n]-(3+2*n)*a[n])/(2*z0*(n+1))))
    cells.append([ai,si]);end_a=sum(ai);end_s=sum(si)
result=dict(pieces=pieces,degree=degree,scale=scale,coefficients=cells)
Path(sys.argv[3] if len(sys.argv) > 3 else 'rebuilt-mono-tube.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
print('Trial at z=69/40:',2*last*D(end_a)/scale,'s',D(end_s)/scale)
