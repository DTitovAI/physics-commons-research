"""Exact finite algebra checks for PC-727. No PDE solution is assumed."""
from random import Random
from fractions import Fraction as Q

rng = Random(727)
n = 4096
for _ in range(n):
    # Jets of psi. v=(psi_y,-psi_x). Independent mixed derivatives commute.
    x,y,xx,xy,yy,xxx,xxy,xyy,yyy = [rng.randint(-19,19) for _ in range(9)]
    v,w = y,-x
    vx,vy,wx,wy = xy,yy,-xx,-xy
    lapv,lapw = xxy+yyy,-xxx-xyy
    om = wx-vy
    omx,omy = -xxx-xyy,-xxy-yyy
    assert vx+wy == 0 and (lapv,lapw) == (-omy,omx)
    assert v*lapw-w*lapv == v*omx+w*omy
    conv = (v*vx+w*vy, v*wx+w*wy)
    grad_k = (v*vx+w*wx, v*vy+w*wy)
    assert (conv[0]-grad_k[0],conv[1]-grad_k[1]) == (om*x,om*y)
    # Poisson source and the head source after subtracting v dot Laplacian.
    lap_p = -(vx*vx+2*vy*wx+wy*wy)
    assert lap_p == 2*(vx*wy-vy*wx)
    assert lap_p + vx*vx+vy*vy+wx*wx+wy*wy == om*om
    eps = Q(rng.randrange(1,100),101)
    px,py = eps*lapv-conv[0],eps*lapw-conv[1]
    hx,hy = px+grad_k[0],py+grad_k[1]
    assert (-hy,hx) == (om*v-eps*omx,om*w-eps*omy)
    # Pullback derivative U dot grad Q(x,psi) and traction energy sign.
    a,b = rng.randint(-10,10),rng.randint(-10,10)
    assert v*(a+b*x)+w*b*y == v*a
    normal = Q(3*v+4*w,5)
    deviation = (v-a)**2+(w-b)**2
    alpha = Q(1,7)
    assert normal*deviation/2+(alpha-normal/2)*deviation == alpha*deviation

# Geometry of the block. Distances include both sides of a possibly short block.
count = 0
for length in range(1,161):
    for j in range(length):
        d=min(j,length-1-j)
        if d<10:
            continue
        R=2**(length-1)
        r=2**j
        T=2**d//32
        assert T>20 and 20*T*r<R and Q(T,r)<=Q(1,32)
        assert Q(1,T) == Q(32,2**d)
        count+=1
print("Exact solenoidal jets, head, angular current, pullback, boundary:",n)
print("Interior block indices with correct compensator clearance:",count)
print("No analytic existence or limiting claim is tested here.")

