"""Diagnostic only. Integrate the actual continuous energy distribution at 85 decimal digits."""
import mpmath as m
m.mp.dps = 85
wc=m.mpf(37)/40
a=m.mpf(1)/2
delta=m.mpf(10)**-40
lc=a*m.sqrt(1-wc)
for s in [m.mpf(1), m.mpf('0.9'), m.mpf('0.859')]:
    w=wc*s*s
    l=a*m.sqrt(1-w)
    norm=(lc/l)**4/(a**3*m.sqrt(wc))
    def moment(kernel):
        bump=m.mpf(35)/32*m.quad(lambda q:(1-q*q)**3*kernel(a+delta*q),[-1,1])
        tail=delta*m.quad(lambda e:(1-e)*kernel(e),[l,1])
        return norm*(bump+tail)
    density=moment(lambda e:e**2*m.sqrt(e*e-l*l))
    pressure3=moment(lambda e:(e*e-l*l)**m.mpf('1.5'))
    d=(1-wc)**2*s/(1-w)**2
    err=max(abs(density-d),abs(pressure3-w*d))/delta
    if not (0 <= err < 512):
        raise ValueError('moment diagnostic failed')
    print('s =',m.nstr(s,4),'maximum discrepancy divided by delta =',m.nstr(err,15))
