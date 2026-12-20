import numpy as np
S,T=np.meshgrid(np.linspace(0,2,401),np.linspace(-2,2,801)); pi=np.pi
a=pi**2/12; c=1/12-1/(2*pi**2);D=1+S*T/12
Mx=(1+(S*S+S*T)/4+S**3*T/80)/D
My=(1+(T*T+S*T)/4+T**3*S/80)/D
Z=(D+S*T/2/pi**2-8*(S+T)**2/pi**4/D)/(D-S*T/2/pi**2)
Zl=pi*pi*((1/12+S*T/80)/D-((S+T)/12/D)**2)
Wmax=D**2/(a*a*Mx*My)
def report(name,z):
 j=np.unravel_index(np.argmin(z), S.shape)
 print(name,'min',z[j], 's,t',S[j],T[j], 'max',z.max())
report('Z',Z)
for w in (Z,np.maximum(Z,Zl)):
 q=(w*(Mx-c*S*S*w)*(My-c*T*T*w)-D**2)/np.maximum(S*S+T*T,1e-9)
 q[200*2,0]=1
 report('gap',q)
report('threshold', (1-a)*Mx-c*S*S*Wmax)
report('monotone',1-2*(c*S*S*Wmax/Mx + c*T*T*Wmax/My))
report('monotone via linear', (1-a)*Mx-c*S*S*Z)
