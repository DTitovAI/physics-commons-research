"""Independent five-point control. Emit the calibration SLP on stdout."""
def emit(op,x,y):
    v="m"+str(len(lines))
    lines.append(f"{v} = {op} {x} {y}")
    return v
def add(x,y):return emit('add',x,y)
def sub(x,y):return emit('sub',x,y)
def mul(x,y):return emit('mul',x,y)
def sq(x):return mul(x,x)
def dot(i,j):
    q=[mul(f'p{i}_{k}',f'p{j}_{k}') for k in range(4)]
    return sub(sub(sub(*q[:2]),q[2]),q[3])

lines=[]
a,b,c,d,e=(dot(i,j) for i,j in ((1,2),(3,4),(1,3),(2,4),(1,4)))
A,B=add(a,b),add(c,d)
J=add(A,B)
F=add(J,e)
p,q=add(a,e),add(b,e)
u,v,w,l=add(p,c),add(q,c),add(p,d),add(q,d)
x,y,z=mul(a,b),mul(c,d),mul(e,F)
h=add(x,y)
xy=mul(x,y)
uv,wl=mul(u,v),mul(w,l)
den=mul(mul(xy,z),mul(uv,wl))
r=add(mul(a,wl),mul(b,uv))
s=add(mul(c,mul(v,l)),mul(d,mul(u,w)))
t=sub(mul(e,mul(v,w)),mul(F,mul(u,l)))
num=sub(add(mul(sub(y,z),r),mul(sub(x,z),s)),mul(h,t))
I=sub(sq(J),mul(A,B))
half=sub(mul(2,I),mul(3,sub(h,z)))
gram=sub(sq(add(h,z)),mul(4,xy))
four=sub(sq(half),mul(3,gram))
val=emit('div',mul(432,mul(num,four)),den)
print(*lines,'return '+val,sep='\n')
