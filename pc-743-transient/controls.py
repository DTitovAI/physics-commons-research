"""Refine time and space separately. Reverse a at identical initial in-plane stress."""
from evolve import simulate
from state import sample
for a in (.02,-.02):
    ans=sample(a)
    print('initial a',a,'W, Jdot, self, mixed, zz',*(format(ans[n],'.10g') for n in ('W','Jdot','self','mixed','zz')))
    assert ans['W']*a>0 and ans['Jdot']*a>0 and ans['self']<0
    assert abs(ans['W'])>ans['I']
for M,N,B,nt,a in [(4,32,20,512,.02),(4,32,20,256,-.02)]:
    s=simulate(M,N,B,nt,a=a)
    print('M,N,B,steps,a',M,N,B,nt,a)
    for n in ('W','W2','I','A','mixed','zz','storage','defect4','defect5','low'):
        print(n,format(s[n],'.10g'))
    assert s['storage']*a>0 and s['W']*a>0
    assert abs(s['defect4'])<1.e-5 and abs(s['defect5'])<1.e-9
    assert abs(s['W']-s['W2'])>s['I']+s['A']
