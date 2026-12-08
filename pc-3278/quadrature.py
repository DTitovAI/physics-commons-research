import numpy as np
pi=np.pi
z,h=np.polynomial.legendre.leggauss(48)
r=(z[:,None]+1)*.5
s=(1-r)*(z[None,:]+1)*.5
weight=h[:,None]*h[None,:]/4*(1-r)*np.sqrt(3)/2
x=r+s/2-.5
y=np.sqrt(3)/2*(s-1/3)
a=2*pi*x/3
b=pi*s
u,v=np.sin(2*a)+2*np.sin(a)*np.cos(b),np.cos(2*a)-2*np.cos(a)*np.cos(b)
ux,vx=2*pi/3*(2*np.cos(2*a)+2*np.cos(a)*np.cos(b)),2*pi/3*(-2*np.sin(2*a)+2*np.sin(a)*np.cos(b))
uy,vy=2*pi/np.sqrt(3)*(-2*np.sin(a)*np.sin(b)),2*pi/np.sqrt(3)*(2*np.cos(a)*np.sin(b))
m=16*pi**2/9
U=3*np.sqrt(3)/8
def itg(v):return (weight*v).sum()
D=itg(ux*vy-uy*vx)
print("D",D,"mass",D/(2*m*U),"coefficient in gap",D/(2*m*U)*5*pi/3)
for c in [1,x,y]:
 for i,j in [(0,0),(0,1),(1,1)]:
  F=itg(c*[u,v][i]*[u,v][j])/U
  G=itg(c*([ux,vx][i]*[ux,vx][j]+[uy,vy][i]*[uy,vy][j]))/(m*U)
  print(i,j,"F,G,avg",F,G,(17*G+8*F)/25)
