# An exact CZ exists below 7.61139

This part has its own verifier, [upper.py](upper.py), and input [angles.txt](angles.txt). Its conclusion is separate from the lower-bound score. No floating-point value is used to make a verification decision.

## Pulse family and reduction to three real equations

Set $N=4096$, $t_j=(2j+1-N)/(2N)$, $0\le j<N$. The first $N/2$ angles $q_j$ are the integers in the file divided by $10^{12}$. Set $q_{N-1-j}=-q_j$. For three real parameters $x=(S,a,b)$ take $N$ consecutive steps of duration $S/N$, with drive

$$
u_j=\exp(i\theta_j),\qquad \theta_j=q_j+a t_j+b\,\mathrm{sign}(t_j).
$$

Every member has unit drive magnitude. In sector $k$ write $A_k$ for the ground amplitude and $E_k=i b_k/\sqrt{k}$ for the rescaled excited amplitude, where $b_k$ denotes the physical excited amplitude. With $h=S/(2N)$, $c=\cos(\sqrt{k}h)$, $d=\sin(\sqrt{k}h)/\sqrt{k}$ the exact step is

$$
\binom{A'_k}{E'_k}=
\begin{pmatrix}c&-k u_j d\\ \bar u_j d&c\end{pmatrix}
\binom{A_k}{E_k}.
$$

In the physical basis $(A_k,b_k)$, the step with conjugate drive is the transpose of the original step. Antisymmetry of the angle list therefore makes the full physical propagator symmetric. Each factor is in $\mathrm{SU}(2)$. A symmetric $\mathrm{SU}(2)$ matrix has purely imaginary off-diagonal entries, so the final $E_k$ are real for every triple in the family.

Starting both sectors in $(1,0)$, put $Z=A_2\overline{A_1}^2$ at the end and define

$$
F(x)=(\operatorname{Re} E_1,\operatorname{Re} E_2,\operatorname{Im} Z).
$$

At a zero of $F$ both sectors return exactly, and unitarity gives $|Z|=1$. The extra test $\operatorname{Re}Z<0$ selects $Z=-1$, hence $A_2=-A_1^2$. This is the entire required phase condition, including the freedom in the single-qubit phase.

## A contraction on a closed cube

Take $x_0=(7.611389401236,0,0)$ and $r=10^{-9}$. All decimal constants here are exact. Let $B$ be the closed cube of radius $r$ about $x_0$ in the sup norm. Use

$$
Q=10^{-5}\begin{pmatrix}
-184546&232566&13081\\
208381&256370&113443\\
-45996&-38773&15589
\end{pmatrix}.
$$

The script encloses $F(x_0)$ and independently encloses the Jacobian $J(B)$ and $\operatorname{Re}Z(B)$ over the whole cube. Derivatives of each step are propagated by the product rule. In particular $c_S=-kd/(2N)$, $d_S=c/(2N)$ and the angle derivatives of $u_j$ multiply $i u_j$ by $t_j$ or by its sign. The phase intervals allow separate choices at each step, an enlargement of the domain.

The computed bounds, rounded outwards for display, are

- $\|QF(x_0)\|_\infty<5\cdot10^{-13}$.
- $\sup_{x\in B}\|I-QJ(x)\|_\infty<4\cdot10^{-5}$ in the induced row-sum norm.
- $\sup_{x\in B}\operatorname{Re}Z(x)<-0.99999$.

Thus $x\mapsto x-QF(x)$ contracts $B$ into itself, since $5\cdot10^{-13}+4\cdot10^{-5}r<r$. The norm test also makes $QJ(x_0)$ invertible and hence $Q$ invertible. The fixed point is a true zero of $F$ on the desired branch. Its duration is at most **7.611389402236**, strictly below 7.61139. The existence statement concerns the corrected parameters in the cube. The center alone need not implement an exact gate.

## Arithmetic and provenance

All interval endpoints are integers in units of $2^{-144}$. Products and divisions use outward integer rounding. The cosine and scaled sine use Taylor terms through degrees 38 and 39 respectively, evaluated by nested multiplication. Every argument obeys $|\sqrt{k}x|\le1$. Taylor's theorem bounds each omitted remainder by $1/39!<2^{-144}$, including after the sine is divided by $\sqrt{k}$. The displayed floating-point diagnostics are computed after the exact comparisons.

For discovery, the single-frequency shape in [Locher et al., Eq. (6) and Table I](https://arxiv.org/pdf/2512.00843v2#page=23) supplied a numerical starting point. A centered linear phase absorbs the detuning. A three-variable correction on the discretized family followed by optimization with seven additional odd harmonics yielded the archived phase sequence. [pulse_search.py](search/pulse_search.py) records this calculation. The proof uses only the explicit angles, the exact step and the interval test.
