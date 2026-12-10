# An exactly solvable finite-speed feedback model for GHZ fidelity

Let $n\ge2$ qubits start in $g=(|0^n\rangle+|1^n\rangle)/\sqrt2$. Qubit $j$ suffers independent Poisson phase flips $Z_j$ at rate $\gamma_j$, with $\Gamma=\sum_j\gamma_j>0$. These give the Lindblad dissipators $\gamma_j(Z_j\rho Z_j-\rho)$. Counting the individual environmental jumps gives a state-independent record. A controller can observe the events at predictable rates $0\le r_j\le\gamma_j$, with $\sum_j r_j\le k$, by thinning the respective streams. Each recorded click applies a known $Z_j$. Between observations the missed events give the dissipators with rates $\gamma_j-r_j$. Allow arbitrary causal Hamiltonian controls $H$ on the register with $\|H\|_{\mathrm{op}}\le\mu$, with no constraint on switching rate. The register has no additional syndrome measurement, fresh ancilla or reset. The cap $k$ has units of observed events per unit time. This specifies a counting instrument distinct from the homodyne/heterodyne apparatus in the four-qubit Dicke benchmark. [General problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2573) · [Monitored noise without state information](https://arxiv.org/abs/1401.4493)

With fidelity $F_t=\langle g|\rho_t|g\rangle$, maximize $\limsup_{T\to\infty}T^{-1}\int_0^T\mathbb E F_t\,dt$. The optimal value $G$ is as follows.

- For $k<\Gamma$, $G=1/2$ for every $\mu$.
- For $k\ge\Gamma$ and $\mu=0$, $G=1/2$.
- For $k\ge\Gamma$ and $\mu>0$, let $w$ be the unique root of $\tan w-w=\mu/\Gamma$ in $(0,\pi/2)$. Then
$$
 G=\frac12\left(1+\frac{\sin w}{1+(\Gamma/\mu)w}\right).
$$
One single-qubit control attains the upper bound even against controllers acting jointly on all $n$ qubits.

## Incomplete counting

Along each conditional trajectory unitary controls and detected flips preserve purity. Between detected flips a direct trace calculation gives
$$
 \frac{d}{dt}\operatorname{Tr}\rho^2
 =-\sum_j(\gamma_j-r_j)\|[Z_j,\rho]\|_{\mathrm{HS}}^2 .
$$
For $c=\langle0^n|\rho|1^n\rangle$, the two corresponding off-diagonal entries give $\|[Z_j,\rho]\|_{\mathrm{HS}}^2\ge8|c|^2$ for every $j$. Hence, pathwise, when $k<\Gamma$,
$$
 \frac1T\int_0^T F_t\,dt
 \le\frac12+\sqrt{\frac{\operatorname{Tr}\rho_0^2-2^{-n}}{8(\Gamma-k)T}} .
$$
We used $F_t\le1/2+|c|$ and Cauchy–Schwarz. With no drive, the ensemble fidelity is $(1+\exp(-2\Gamma t))/2$, proving attainability of the limiting value. This also handles zero drive with complete counting. In particular the long-time statement makes no assertion of immediate loss of coherence when one click goes undetected.

## Complete counting and the scalar control problem

A full record can simulate thinner records by discarding observations according to the prescribed predictable rule, including any classical randomization. It is therefore sufficient for the upper bound to allow complete counting. For a realized full history the conditional state is pure and evolves unitarily between Poisson events. Set $S=X_1\cdots X_n$, $\Pi=(I+S)/2$, $p=\langle\Pi\rangle$ and $x=\arccos\sqrt p\in[0,L]$, $L=\pi/2$. Since $g$ lies in the range of $\Pi$, $F_t\le f(x)=\cos^2 x$. Every flip anticommutes with $S$, so a click maps $x$ to $L-x$, at total rate $\Gamma$. Between clicks $|\dot p|\le2\mu\sqrt{p(1-p)}$, by separating the two components of the state in the projector commutator. In particular $|\dot x|\le\mu$, also across endpoint visits by continuity (equivalently $x$ is distance to the range of $\Pi$ in pure-state angle).

This bounds every controller by a scalar process with speed bounded by $\mu$ and Poisson reflection. Write
$$
 a=(L-w)/2,\quad r=\Gamma/\mu,\quad \delta=2G-1=\frac{\sin w}{1+rw}.
$$
The defining equation of $w$ gives $r\delta=\cos w=\sin(2a)$. We verify the optimum over all causal controls by constructing a bounded $C^1$ function $h$ with
$$
 f(x)+\mu|h'(x)|+\Gamma\big[h(L-x)-h(x)\big]=G. \tag{1}
$$
On the middle interval $a\le x\le L-a$, set
$$
 \mu h'(x)=f(x)-f(a)+r\delta(x-a),\qquad h(a)=0 .
$$
This derivative is nonpositive because $\sin(2x)\ge\sin(2a)$ on the interval. Summing the derivatives at $x,L-x$ and using $2f(a)-1=\delta(1+rw)$ gives $\mu[h'(x)+h'(L-x)]=-\delta$. By integration from $L/2$ this gives $h(x)-h(L-x)=-\delta(x-L/2)/\mu$, which verifies (1) on the middle interval.

For $0\le x<a$, define the two outer derivatives by
$$
 \mu h'(x)=u(x)=\int_x^a e^{-2r(s-x)}[\sin(2a)-\sin(2s)]\,ds,\qquad
 \mu h'(L-x)=u(x)-\delta .
$$
Extend $h$ by integrating from the ends of the middle interval. The derivatives match since at $a,L-a$ their values multiplied by $\mu$ are $0,-\delta$. The integral gives $0\le u\le\delta/2$. Also $u'=\sin(2x)-r\delta+2ru$, and the derivative of $h(x)-h(L-x)$ is $(2u-\delta)/\mu$. Thus $u=G-f(x)+\Gamma[h(x)-h(L-x)]$ by differentiating and checking at $a$. At the reflected point use $f(x)+f(L-x)=1$ and $\delta=2G-1$ to verify (1) there as well.

For an arbitrary predictable drift $v$ with $|v|\le\mu$, the generator contributes $v h'(x)+\Gamma[h(L-x)-h(x)]$. Integration using the compensated Poisson count gives $\mathbb E\int_0^T f(x_t)dt\le GT+h(x_0)-\mathbb E h(x_T)$. This proves the desired asymptotic upper bound. The policy moving at speed $\mu$ toward $a$ and holding there attains equality in the generator equation, including at the endpoints where its motion is inward.

## Physical control and a second calculation

Put $g_-=(|0^n\rangle-|1^n\rangle)/\sqrt2$. On the span of $g,g_-$, each $Z_j$ interchanges the two states. A drive $H=\pm\mu Z_1$ or $0$ keeps the state of the form $\cos\theta\,g-i\sin\theta\,g_-$, up to phase. The controller knows $\theta$ from the applied controls and clicks, since a click adds $\pi/2$ modulo $\pi$. Selecting the sign toward the nearer angle with $x=\arccos|\cos\theta|=a$, and holding at $a$, realizes the scalar policy. The sign always exists up to the next boundary or click and $F=f(x)$ identically.

Independently, for any chosen holding angle $b\in[0,L/2)$, the recurrent interval is $[b,L-b]$. Its stationary law has an atom of mass $c=1/[1+r(L-2b)]$ at $b$, and constant interior density $rc$. This follows directly on integrating the generator against this law. The drift boundary term cancels jumps of the atom, and reflection preserves the uniform interior density. A no-click interval of length $L/\mu$ returns every trajectory to $b$, so this law also describes the limiting performance. As $f(x)+f(L-x)=1$, the mean fidelity is
$$
 G_b=\tfrac12+\frac{\cos(2b)}{2[1+r(L-2b)]}.
$$
It is maximized at $b=a$. On writing $w=L-2b$, its derivative changes sign once because $\tan w-w$ increases strictly from zero to infinity. This calculation checks the achievable value. The verification function in (1) is what proves optimality against controls outside this family. At $\mu=\Gamma$ the optimum is $0.7123038771\ldots$, while always returning to the target gives $0.6944922648\ldots$. [Reproduction code](verify.py)
