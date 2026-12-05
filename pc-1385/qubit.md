# Exact finite thresholds for a thermal driven qubit

Take $H=\Omega X/2$, $L_+=\sqrt d\,|g\rangle\langle e|$, $L_-=\sqrt u\,|e\rangle\langle g|$, with jumps counted $+1,-1$. The bath entropy per net jump is $s_b=\log(d/u)$. Use $d=3/4$, $u=1/4$, $\Omega=1/\sqrt2$, measuring time in units of $(d+u)^{-1}$. Start in the stationary state. Every positive integer threshold is hit at exactly $a$ and resets the qubit to $g$. Menczel et al. already study first-passage propagators in this class of models. [Menczel et al., driven-qubit example](https://arxiv.org/html/2508.18614v2)

For the triple $(\rho_{gg},\rho_{ee},\operatorname{Im}\rho_{ge})$, the stationary vector is $(5/8,3/8,\sqrt2/8)$ and $j=1/8$. Tilting downward and upward jumps by $e^k,e^{-k}$, respectively, gives the matrix
$$
G_k=\begin{pmatrix}-u&d e^k&-\Omega\\ u e^{-k}&-d&\Omega\\
                 \Omega/2&-\Omega/2&-(d+u)/2\end{pmatrix}.
$$
The real coherence decouples. For a positive Laplace variable $s$ close to zero, select the real root $k(0)=0$ for which the leading tilted eigenvalue is $s$. Put $X_s=\Omega^2/[2(s+(d+u)/2)]$. The left eigenobservable normalized on $g$ has components $1,b_s,\Omega(b_s-1)/(s+(d+u)/2)$ and satisfies
$$
d(e^k-1)+u(e^{-k}-1)=2s+s(s+d+u)/X_s,\qquad
b_s=\frac{d e^k+X_s}{s+d+X_s}.
$$
The third component multiplies $\operatorname{Im}\rho_{ge}$ in the expectation. The observable is positive definite for small real $s$ by continuity from the identity.

For any initial state $\rho$, the martingale $e^{kJ_t-st}\operatorname{tr}(V_s\rho_t^c)$ from this eigenobservable gives
$$\mathbb E_\rho e^{-sT_a}= e^{-ak(s)}\operatorname{tr}(V_s\rho).$$
Indeed $J_{t\wedge T_a}\le a$, $k(s)>0$, and the survival contribution tends to zero. The terminal observation equals one by the fixed reset. The initial factor retains the stationary-start correction. Differentiating its logarithm yields
$$
\mathbb E_\pi T_a=8a-\tfrac52,\qquad
\operatorname{Var}_\pi T_a=104a-\tfrac{101}4 .
$$
These are in the above time units for every positive integer $a$. Direct evolution on a truncated current lattice with two distinct lower cutoffs checks both moments at five thresholds. An exact symbolic derivation has no current-space cutoff. [Check](verify.py) · [Output](verification.json)

For (3) of the proof, $c_+=2/7$, $j_1=3/56$, $\Delta U=5/16$, $\Delta U_1=3/112$. The squared normalized response is the square of $12(4a-1)/[7(16a-5)]$. The exact information budget is $F_*=2a/7-15/196$. The stopped-entropy budget is $B_*=(a/2-5/32)\log3+5/392$. At $a=1$, (3) gives $\mathrm{CV}^2\ge0.55989$, the information-cost version gives $\mathrm{CV}^2\ge1.04495$ and the exact value is $315/121$. The verifier certifies the gap for all positive integers by a polynomial sign test.

Here $\Delta K=-\operatorname{atanh}(\sqrt3/4)/(4\sqrt3)$ and $\Sigma_*=a\log 3+\Delta K$. This follows by diagonalizing the stationary Bloch vector of length $\sqrt3/4$ with $z$ component $1/4$. The uncorrected product $\Sigma_*\mathrm{CV}^2$ lies above 2 at thresholds 1, 2 and 3, but **below 2 at every threshold from 4 onwards**. To check the whole tail it suffices that $\Delta K<0$, $4\log3\,\mathrm{CV}^2(4)<2$, and
$$
\frac{d}{da}\big[a\,\mathrm{CV}^2(a)\big]=\frac{505-2544a}{(16a-5)^3}<0,\quad a\ge1 .
$$
The finite sign checks use rigorous positive-series remainder bounds for the logarithm and the endpoint offset. The corrected inequality (3) stays valid throughout. The fact that a driven quantum system can cross below the classical steady-time TUR product is already known; this example specifies exactly where the crossing occurs in the integer first-passage threshold from stationarity.

For comparison, a homogeneous classical ring with clockwise and anticlockwise rates $p>q$ at each site gives a difference of independent Poisson counts. At integer $a$ its first-passage relative variance is $(p+q)/[a(p-q)]$. With $U=0$, $c=(p-q)/(p+q)$, the $F_*$ version gives equality at every $a$ and the entropy version gives $2/[a\log(p/q)]$. This illustrates the stationary-response and stopping corrections separately.
