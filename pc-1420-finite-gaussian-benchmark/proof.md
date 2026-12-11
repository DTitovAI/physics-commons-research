# Finite-copy Helstrom intervals for noisy Gaussian return–idler pairs

## Statement and scope

This is a theoretical, partial answer to PC-1420 for independent identically distributed pairs, equal priors, a known phase and the Gaussian model specified below. We construct a finite joint POVM and certify its error relative to the infinite-dimensional Helstrom limit. At four pairs in the example, the larger cutoff gives an error in $[0.478913865886,0.478913865887]$, the optimum lies in $[0.478913865708,0.478913865887]$, and their ratio is at most $1.000000000372$. For the equal-energy coherent probe with its own optimal measurement the error lies in $[0.483347847615,0.483347849374]$. An associated sequence of theoretical finite POVMs has an asymptotic error exponent at least $1.5149$ times that possible with the coherent probe. All numbers concern the declared model with idler attenuation. The experiment, measured hardware losses and noise, and a measured error exponent remain open.

## Gaussian operators and ladders

Let $a=\langle r^\dagger r\rangle$, $b=\langle i^\dagger i\rangle$, $c=\langle ri\rangle$ under one hypothesis, with zero means and no other anomalous or intermode normal second moments. Define
\[
 D=(1+a)(1+b)-|c|^2,\quad f=1/D,\quad
 u=1-(1+b)/D,\quad v=1-(1+a)/D,\quad z=c/D .
\]
Physical covariances satisfy $|c|^2\le\min(a(1+b),b(1+a))$ by Cauchy–Schwarz, so $u,v\ge0$. With $N_R,N_I$ the total number operators for the two sets of $M$ modes, let $K_+=\sum_jr_j^\dagger i_j^\dagger$ and $K_-=K_+^\dagger$. The state has matrix elements given by the factorization
\[
 \rho^{\otimes M}= f^M e^{zK_+}u^{N_R}v^{N_I}e^{\bar zK_-}.
\]
Indeed the single-pair coherent-state diagonal of the right side is
$f\exp[-(1+b)|\alpha|^2/D-(1+a)|\beta|^2/D+
(c\bar\alpha\bar\beta+\bar c\alpha\beta)/D]$.
This is the Gaussian Husimi diagonal at the stated covariance. Its power series, after multiplication by $e^{|\alpha|^2+|\beta|^2}$, uniquely determines all Fock matrix elements by coefficient extraction. Tensoring gives the factorization. It holds in this matrix-element sense also when $u$ or $v$ vanish, with $0^0=1$.

Write $d_M(p)=\binom{M+p-1}{p}$ for $p\ge0$, zero otherwise. In the bidegree $(p,q)$ take the primitive space $\ker K_-$ with multiplicity
\[
 g_{pq}=d_M(p)d_M(q)-d_M(p-1)d_M(q-1).
\]
In fact $[K_-,K_+]=M+N_R+N_I$, so on every fixed bidegree $K_+$ is injective. The orthogonal complement of its image from bidegree $(p-1,q-1)$ is precisely the given kernel. For any unit primitive vector $h$ in bidegree $(p,q)$, put $s=M+p+q$ and $A_j=j!(s)_j$ with rising factorial $(s)_j$. The normalized vectors $|j,h\rangle=K_+^j h/\sqrt{A_j}$ form a ladder. The commutator gives $K_-K_+^j h=j(s+j-1)K_+^{j-1} h$ by induction. The bidegree decomposition and this identity give mutually orthogonal ladders spanning Fock space. Both hypotheses act by the same matrix on each copy of a ladder with given primitive degrees. This uses the standard multimode $SU(1,1)$ squeezing algebra. [Shaterzadeh-Yazdi, Turner and Sanders](https://arxiv.org/abs/0710.3205). [Leverrier](https://arxiv.org/abs/1612.05080).

Use $P=\mathbf1_{\{N_R\le R,N_I\le I\}}$. For $p\le R,q\le I$ retain $j=0,\ldots,\min(R-p,I-q)$. For hypothesis $h$ the compressed block entries are
\[
 B_h(i,j)= f_h^M\sqrt{A_iA_j}\sum_{\ell=0}^{\min(i,j)}
 \frac{u_h^{p+\ell}v_h^{q+\ell}z_h^{i-\ell}\bar z_h^{j-\ell}}
 {A_\ell(i-\ell)!(j-\ell)!}.
\]
Expanding both exponential factors and lowering to rung $\ell$ gives the formula. In particular no emission or absorption paths through discarded rungs have been approximated within this compression.

## Measurement and tail certificate

Inside $P$, use the sign of $B_1-B_0$ to decide between the two hypotheses in each ladder, acting as the identity on each multiplicity space. Outside $P$, decide with a fair coin. Only membership in the retained subspace need be tested. Reading out the individual photon totals inside that subspace would generally destroy the required coherences. Equal-prior error for this ideal measurement follows from the binary decision rule:
\[
 U=\tfrac12-\tfrac14\sum_{p,q}g_{pq}\|B_1-B_0\|_1 .
\]
For each hypothesis let $t_h=\operatorname{tr}[(1-P)\rho_h^{\otimes M}]$. For a normalized pure state with discarded weight $t$, the trace norm of its difference from its subnormalized compression is $\sqrt{4t-3t^2}\le2\sqrt t$ by diagonalizing the two-by-two matrix. Purification and trace-norm contraction give the same upper bound for a mixed state. Thus
\[
 U-\tfrac12(\sqrt{t_0}+\sqrt{t_1})\le P_{\rm H}(M)\le U.
\]
The return and idler marginals are individually products of thermal states. A union bound gives $t_h\le T_M(R,a_h)+T_M(I,b_h)$, where
\[
 T_M(k,n)=1-\sum_{j=0}^k d_M(j)n^j/(1+n)^{j+M}.
\]
These tails can be computed exactly at rational means. At fixed $M$ and target relative overhead the cutoffs can be increased until the certified ratio $U/(U-\delta)$ meets the chosen target, whenever the original states have positive optimal error. The two-dimensional array contains at most $(R+1)(I+1)$ blocks of size at most $1+\min(R,I)$. These are classical calculation sizes. The construction specifies an abstract joint measurement, without prescribing a hardware realization.

## Declared finite example and rigorous calculation

Take signal brightness $N_s=65/1024$, return fraction $\kappa=4/65$, mean thermal background $B=4$ in the received mode, and vacuum idler transmissivity $\eta=16/25$. Under the weak-return hypothesis set the input bath mean to $B/(1-\kappa)$ so that both hypotheses have the same received background. This standard calibration avoids an extra signal from a change in the background temperature. The covariance triples are
\[
 (a_0,b_0,c_0)=(4,13/320,0),\qquad
 (a_1,b_1,c_1)=(4+1/256,13/320,33/640).
\]
Indeed $b=\eta N_s$ and $c_1=\sqrt{\kappa\eta N_s(1+N_s)}$. Take $M=4$ and a target relative overhead of $0.1\%$. At $R=130,I=9$ the full retained Hilbert space has dimension $\binom{134}{4}\binom{13}{4}=9\,181\,136\,965$. All $1\,310$ blocks have order at most ten. This smaller cutoff certifies a relative overhead below $0.00555\%$. Increasing the cutoffs to $R=245,I=17$ yields the tighter intervals in the statement. The full retained dimension is then $935\,698\,646\,610$, represented by $4\,428$ blocks of order at most 18. The cutoff contributes at most $1.78\times10^{-10}$ in absolute error. The arithmetic uncertainty in the cutoff measurement error is below $10^{-14}$. All endpoints have been rounded outwards. [Verification output](verification.json).

The integer error check works as follows. Multiply each matrix by its multiplicity before enclosure. Each entry is a rational times a square root of a known integer in this real example. Integer square root truncates it to an integer matrix $T$ at scale $s_0=2^{74}$ with entry error at most $1/s_0$, hence trace-norm error at most $n^2/s_0$ for an $n$-dimensional block (use the entrywise sum). A numerical eigensolver proposes real eigenvectors and eigenvalues, rounded to dyadics $Q,\Lambda$. All residuals are then bounded with integers. Put $\gamma=\|Q^{\mathsf T}Q-I\|_{\infty}$, the maximum absolute row sum, and $b=\sum_{ij}|(T/s_0-Q\Lambda Q^\mathsf T)_{ij}|$. The code confirms $\gamma<1$. Multiplication on each side by $Q$ bounds the trace norm by $(1+\gamma)\|\Lambda\|_1$; applying its inverse gives the corresponding lower bound $(1-\gamma)\|\Lambda\|_1$. The absolute trace-norm error relative to $\|\Lambda\|_1$ is therefore at most $n^2/s_0+b+\gamma\|\Lambda\|_1$. These errors are accumulated before the final division by four. A separate calculation constructs small full tensor matrices by coherent-state coefficient extraction and checks all eigenvalues, with multiplicities, against the reduced blocks. [Arithmetic verifier](verify.py). [Full tensor checks and interval calculation](audit.py). [Audit output](audit.json).

## Comparison with the same-energy coherent probe

Under both hypotheses a coherent probe returns a thermal state with mean noise $B$, displaced under the second hypothesis. With $M$ transmitted coherent modes and total signal energy $MN_s$, a passive transformation collects the displacement into one mode with amplitude $\alpha=\sqrt{M\kappa N_s}$. Both joint states are positive mixtures of coherent states with Gaussian complex amplitudes of variance $B$. Even a receiver that observes the underlying random amplitude exactly has equal-prior error $\frac12\operatorname{erfc}(\alpha/(2\sqrt B))$: the sufficient real quadrature has variance $B/2$. Preparing the mixed quantum state from that classical amplitude can only lose information. Thus this is a lower bound for **any** measurement on the coherent returns. For four modes $\alpha=1/8$, so the optimal coherent error is at least $\frac12\operatorname{erfc}(1/32)\ge\frac12-1/(32\sqrt\pi)>0.48236$. The bounded-number POVM above consequently improves finite-sample error by more than $0.00344$ in absolute probability for this model. The same lower bound and the Gaussian tail asymptotic give an upper bound $\kappa N_s/(4B)=1/4096$ on the optimized coherent error exponent.

A second certified computation evaluates the optimal coherent benchmark itself. In the collective displaced mode write $u=B/(1+B)$ and $z=\alpha/(1+B)$. Its unnormalized coherent-vector kernel is
\[
 (1+B)^{-1}e^{-\alpha^2/(1+B)}\exp(z X+z Y+uXY)
\]
for real displacement, from the Gaussian coherent-state integral. For coefficients $h_{ij}=[X^iY^j]\exp(zX+zY+uXY)$, differentiating in $X$ gives $i h_{ij}=z h_{i-1,j}+u h_{i-1,j-1}$ with $h_{0j}=z^j/j!$. Multiply by $\sqrt{i!j!}$ and the scalar, then subtract the undisplaced thermal diagonal. The other collective modes have identical states under the two hypotheses and contribute trace norm factor one. Bound $e^{-1/320}$ between successive alternating Taylor sums of degree 9 and 10. The effect of choosing the lower scalar $e_{\rm lo}$ has trace norm at most $(e_{\rm hi}-e_{\rm lo})/e_{\rm lo}$, by positivity and the unit trace of the true state.

The undisplaced number tail above $K$ is $u^{K+1}$. For the displaced state, mixing Poisson photon counts over its Gaussian coherent amplitude gives
\[
 \mathbb E[v^N]=\frac{1}{1-B(v-1)}
 \exp\left(\frac{\alpha^2(v-1)}{1-B(v-1)}\right).
\]
Use Markov's inequality with $v=123/100$ and bound the exponential by $1/(1-x)$ for the displayed argument $0<x<1$. Apply the same compression and integer residual bounds at $K=200$. This gives the stated coherent interval and proves an absolute improvement greater than $0.00443398$ at the larger quantum cutoff, about $0.4434$ percentage points in four-pair error probability. [Coherent benchmark calculation](coherent.py). [Coherent interval](coherent.json).

For a sequence of finite measurements use $R=40M,I=4M$. Each individual thermal tail obeys the Chernoff bound $T_M(k,n)\le e^{-tk}[1-n(e^t-1)]^{-M}$ whenever $n(e^t-1)<1$. On the return choose $e^t=1.1$, and on the idler choose $e^t=2$. Both resulting rates exceed two, so $\delta=O(e^{-M})$. The single-copy quantum half-overlap $Q_{1/2}=\operatorname{tr}(\sqrt{\rho_0}\sqrt{\rho_1})$ gives $P_{\rm H}(M)\le\tfrac12 Q_{1/2}^{\,M}$ by the quantum Chernoff trace inequality. The inequality extends from finite rank by trace-norm approximation and Hilbert–Schmidt convergence of the positive square roots. Hence the exhibited sequence of finite measurements has $\liminf[-M^{-1}\log U_M]\ge-\log Q_{1/2}$ for the value below. [Quantum Chernoff trace inequality](https://arxiv.org/abs/quant-ph/0610027).

For clarity, the half-overlap can be reproduced without any many-mode eigensolver. Let $a=a_1$, $b=b_1$, $c=c_1$ be real positive in the chosen phase, $s=\sqrt{(a+b+1)^2-4c^2}$, $x=(s+a-b-1)/2$, $y=(s-a+b-1)/2$. The modes of means $x,y$ become the correlated pair after two-mode squeezing with $\cosh(2r)=(a+b+1)/s$, $\sinh(2r)=2c/s$. These formulas can also be checked by substitution into the second moments. Taking the square root of a thermal state of mean $n$ gives $g(n)$ times a thermal state of mean $m(n)$, where $g(n)=\sqrt{n+1}+\sqrt n$, $m(n)=n+\sqrt{n(1+n)}$; sum the geometric series of its square-root eigenvalues. Set $v_*=1+m(x)+m(y)$ and
\[
 A=m(x)+v_*\sinh^2r,\quad B'=m(y)+v_*\sinh^2r,\quad C=v_* c/s.
\]
The product overlap of the two normalized Gaussian states is the inverse of $[1+m(a_0)+A][1+m(b_0)+B']-C^2$. For example, integrate the Husimi function of the second Gaussian against the positive Gaussian coherent-state mixture of the first thermal product. Hence
\[
 Q_{1/2}=
 \frac{g(a_0)g(b_0)g(x)g(y)}
 {[1+m(a_0)+A][1+m(b_0)+B']-C^2}
 \in[0.99963015053425,\,0.99963015053426].
\]
Rational interval arithmetic with outward square roots verifies this enclosure. Since $-\log Q_{1/2}\ge1-Q_{1/2}$, the guaranteed exponent divided by the coherent upper bound exceeds $1.5149$. The cutoff sequence also has vanishing relative overhead compared with the optimal quantum test as $M\to\infty$. Indeed canonical purifications of the hypotheses have overlap $Q_{1/2}^{\,M}$. Contractivity under partial trace and the two-pure-state trace distance give $P_{\rm H}(M)\ge[1-\sqrt{1-Q_{1/2}^{2M}}]/2\ge Q_{1/2}^{2M}/4$. Combining this with $0\le U_M-P_{\rm H}(M)\le O(e^{-M})$ proves $U_M/P_{\rm H}(M)\to1$. The gain of $1.5149$ is a conservative, model-dependent lower bound on the asymptotic exponent ratio. The general Gaussian illumination advantage and earlier receiver studies predate this calculation. [Tan et al.](https://arxiv.org/abs/0810.0534). [Correlation-to-displacement receiver](https://arxiv.org/abs/2303.18206).
