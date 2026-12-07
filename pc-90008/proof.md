# A zero unrestricted measurement threshold in the open integrable Ising chain

For [Kangqiao Liu's PC-90008](https://github.com/OpenRSI-Foundation/physics-commons/issues/297), use the stated occupation eigenbasis at $g=0$ with equal weight, measure the first $\lfloor a N\rfloor$ spins in the $X$ basis and keep the last $m=N/4$ as $B$. All logarithms are natural. In the prescribed work accounting, for each fixed $0\le a\le3/4$,
$$
\liminf_{4\mid N,\ N\to\infty}G_N(a,0)\ \ge\ \frac{a^2}{5120}.
\qquad\text{In particular}\qquad a_c(0)=0.
$$
At zero measured sites the gain is exactly zero. This determines **one of the four thresholds**. It uses all unitaries on $B$ without a time bound. The local-control thresholds, the other Hamiltonian and any separation between the two Hamiltonians are left open.

## 1. Correlations predict an extensive entropy decrease

Work in units $J=1$. Write $a_j=(\prod_{l<j}X_l) Z_j$ and $b_j=(\prod_{l<j}X_l)Y_j$ for Majoranas. Then $i a_j b_j=X_j$, $i b_j a_{j+1}=Z_jZ_{j+1}$, and $H=-i a^\top M b$, where $M$ has diagonal $(1.22,1.05,\ldots,1.05)$ and subdiagonal $-1$. For a real SVD $M=U\Sigma V^\top$ the specified eigenstates are fermionic Gaussian states with covariance
$$
\Gamma=\begin{pmatrix}0&R\\-R^\top&0\end{pmatrix},\qquad
R_{jk}=\langle i a_j b_k\rangle,\qquad
R=U\,\mathrm{diag}(\sigma_\alpha)V^\top .
$$
In the uniform average the mode signs $\sigma_\alpha$ are independent fair signs, since each mode occupation is sampled independently. Each $R$ is orthogonal.

Fix the signs for now. Write $y_i$ for the classical outcome of $X_i$, $R_B=R_{B,B}$ and $R_x$ for the conditional covariance block on $B$. Single-mode number measurement preserves Gaussianity for each positive-probability outcome. In these coordinates the update on unmeasured indices for outcome $y$ at $i$ is
$$
R'_{jk}=R_{jk}-\frac{y R_{ji}R_{ik}}{1+y R_{ii}},\qquad
\Pr(y)=(1+y R_{ii})/2 .
$$
This follows by Wick contraction with $(1+y i a_i b_i)/2$. More generally the expectation for equal numbers of distinct $a$ and $b$ factors in fixed order is the corresponding determinant up to ordering and phase. Inserting the projector adds its bordered minor, giving precisely the rank-one determinant update. Unequal counts give zero. This verifies the Gaussian rule also for mixed restrictions. On the contiguous final block the spin and local fermionic descriptions agree: the strings before $B$ cancel for even monomials and odd expectations vanish by parity, which the measurements preserve. This applies after any prefix of the record. See also [Bravyi](https://arxiv.org/abs/quant-ph/0404180) for the Gaussian formalism.

The covariance $C$ of the classical record has $C_{ii}=1-R_{ii}^2$ and $C_{il}=-R_{il}R_{li}$ for $i\ne l$ by Wick's rule. Each absolute row sum is at most $2(1-R_{ii}^2)\le2$ by orthogonality and Cauchy-Schwarz. Thus $\|C\|_{\rm op}\le2$. For $i\in A$ and $j,k\in B$ the same contraction, or averaging over all other outcomes first, gives
$$
\mathbb E_x[(y_i-\mathbb E_x y_i)(R_x-R_B)_{jk}]=-R_{ji}R_{ik}.
$$
For any scalar record function $Z$ the vector of its inner products with the centered outcomes has squared norm at most $2\mathbb E_x |Z|^2$, by the Gram matrix bound. Apply this entrywise and sum to get
$$
2\mathbb E_x\|R_x-R_B\|_F^2\ \ge\ \sum_{i\in A} b_i^* c_i^*,
\qquad b_i^*=\sum_{k\in B}R_{ik}^2,\qquad c_i^*=\sum_{j\in B}R_{ji}^2. \tag{1}
$$
Here the starred scalars are row and column masses. No independence of measurement outcomes was used.

Let $H_2$ be binary entropy and $F(t)=H_2((1+t)/2)$. On $m$ modes the entropy is $\tfrac12\mathrm{tr}\,F(i\Gamma_B)$, by pairing the covariance eigenvalues $\pm\nu_j$. The function $F(t)+t^2/2$ is concave on $[-1,1]$ since $F''=-1/(1-t^2)$ in the interior. Its trace on Hermitian matrices is concave as follows by scalar Jensen in an eigenbasis of the mean. The mean covariance equals the original one. Writing $S_0,S_x$ for the initial and conditional entropies on $B$ gives
$$
I_n=S_0-\mathbb E_x S_x
\ \ge\ \tfrac14\mathbb E_x\|\Gamma_x-\Gamma_B\|_F^2
=\tfrac12\mathbb E_x\|R_x-R_B\|_F^2
\ \ge\ \tfrac14\sum_{i\in A} b_i^* c_i^* . \tag{2}
$$

## 2. The two masses in the specified eigenbasis

We show that each mass approaches $1/4$ in mean absolute error averaged over signs and sites. Both $M^\top M$ and $MM^\top$ have a principal submatrix on indices $2,\ldots,N-1$ with constant diagonal $1+1.05^2$ and off-diagonal $-1.05$. Its eigenangles are $\pi l/(N-1)$, $1\le l\le N-2$, under $\lambda=1+1.05^2-2(1.05)\cos\theta$. By interlacing, all but $O(\sqrt N)$ of the common squared singular values have angles in $[N^{-1/2},\pi-N^{-1/2}]$.

For each such mode, each singular vector has entries $L\sin(j\theta+\phi)$ on indices $2,\ldots,N-1$, by the constant second-order recurrence in the interior. The two remaining entries are $O(|L|)$ by the equations at 2 and $N-1$, whose exterior couplings are bounded away from zero. On every contiguous interval of length $l$ in the interior the sum of squared sines is $l/2+O(1/|\sin\theta|)=l/2+O(\sqrt N)$ by a geometric sum. Normalization gives $L^2=(2/N)(1+O(N^{-1/2}))$, uniformly. In particular each good column of either matrix has mass $1/4+O(N^{-1/2})$ in $B$ and squared entries $O(1/N)$.

For $b_i^*$ the sign quadratic form has matrix $D_i V_B^\top V_B D_i$, where $D_i=\mathrm{diag}(U_{i\alpha})$ and $V_B$ selects the rows in $B$. Its trace, the mean, differs from $1/4$ by at most $O(N^{-1/2})$ plus the total bad-column mass in row $i$. Summed over rows this latter mass is $O(\sqrt N)$. Its variance is bounded by twice the squared Frobenius norm of the quadratic-form matrix by sign pairing. This is at most $2\max_\alpha U_{i\alpha}^2$ since the matrix is positive, has trace at most one and operator norm bounded by the indicated maximum. The sum of these maxima over all rows is $O(\sqrt N)$ by the same good/bad split. Cauchy-Schwarz proves the claimed averaged absolute convergence. Exchange $U,V$ for $c_i^*$.

Both masses are bounded by one, so the product has mean absolute deviation from $1/16$ tending to zero in the same average. Restricting the sum to $A$ still gives vanishing error after division by $N$. Thus (2) implies
$$
\liminf_N\mathbb E_n I_n/m\ \ge\ a/16. \tag{3}
$$

## 3. From entropy to passive energy, uniformly

Let $e_m(s)$ be the energy per spin of the nonnegative-temperature Gibbs state of the isolated $H_B$ with entropy per spin $s\in[0,\log2]$, endpoints by continuity. The single-particle excitation gaps are $2s_j(1.05 I-L)$, where $s_j$ denotes a singular value and $L$ is the one-step lower shift on the isolated block. The triangle inequalities put them in $[0.1,4.1]$. Thus $\|H_B\|/m\le2.05$. In this section all errors are uniform over Gaussian states and records.

With inverse temperature $\beta>0$, $e_m'(s)=1/\beta$. Each mode has entropy at most $(1+x)e^{-x}\le1/x$ at $x=\beta\epsilon>0$, since $e^x\ge x+x^2$ by its cubic Taylor lower bound. Hence $e_m'(s)\ge 0.1s$. Also $ds/d\beta=-\beta\,\mathrm{Var}_\beta(H_B)/m$ and the variance per spin is bounded by $D=4.1^2/4$ by independent thermal modes. Thus $\log2-s\le D\beta^2/2$, giving $e_m'(s)\le\sqrt{D/(2(\log2-s))}$. In particular
$$
0.05(s-t)^2\le e_m(s)-e_m(t)\le\sqrt{2D}\sqrt{s-t}\quad(0\le t\le s\le\log2). \tag{4}
$$

For every Gaussian $\rho$ on $B$ with entropy density $s$, its minimum energy under arbitrary unitary rotation satisfies
$$
E_{\rm p}(\rho)/m=e_m(s)+o(1). \tag{5}
$$
The lower bound is the Gibbs variational principle. Here is an explicit uniform argument for the reverse direction, allowing nonidentical modes. The spectrum of $\rho$ is a product of binary distributions, after Gaussian diagonalization. Under this distribution the random information $-\log p$ has mean $ms$ and variance at most $C m$ since $u(1-u)\log^2(u/(1-u))$ is bounded including its endpoint limits. Ignore zero weights. With probability $1-O(m^{-1/3})$ the information is within $m^{2/3}$ of its mean. This set has at most $\exp(ms+m^{2/3})$ elements.

If $s'=s+3m^{-1/3}\le\log2$, take the same information window for the Gibbs spectrum at $s'$ and also an energy window of radius $m^{2/3}$ about its mean. Their intersection has probability $1-O(m^{-1/3})$ by the variance bounds. Each weight there is at most $\exp(-ms-2m^{2/3})$, so there are enough orthogonal energy eigenvectors to receive all the first set by a unitary. The other weight costs $O(m^{-1/3})$ per spin by the norm bound. Use (4) to replace $e_m(s')$ by $e_m(s)$ with a uniform vanishing error. When $s'>\log2$, use $E_{\rm p}\le0$ by unitary averaging and (4) at $\log2$. This proves (5).

## 4. Positive entropy fluctuations cannot cancel the gain

For each fixed $n$, the entropy of $B$ as the record is revealed is a supermartingale by concavity. Each step changes $i\Gamma_B$ by rank at most two by the measurement formula. Eigenvalue counting functions therefore change by at most two. Since $F$ has total variation $2\log2$, the change in $\tfrac12\mathrm{tr} F$ is at most $2\log2$. Azuma's upper-tail bound with at most $3m$ steps gives
$$
\Pr_x(S_x>S_0+m^{2/3})\le\exp[-c m^{1/3}]
$$
for an absolute $c>0$, or zero with no steps. This estimate is uniform in the eigenstate.

Average energy is unchanged by the remote measurement. With $\delta=(S_0-S_x)/m$, (4) and (5) bound the mean additional ergotropy per spin from below by
$$
\mathbb E_{n,x}[e_m(S_0/m)-e_m(S_x/m)]-o(1)
\ \ge\ 0.05\,\mathbb E_{n,x}(\delta_+)^2-o(1)
\ \ge\ 0.05\,(\mathbb E_n I_n/m)^2-o(1).
$$
Indeed the negative contribution is at most $\sqrt{2D}\,m^{-1/6}$ away from the exceptional event, and uniformly bounded on it. Applying (3) proves the claim. Restoring $J$ multiplies all energies by $J$, already divided out in $G_N$.

## Checks and relation to earlier work

[check_small.py](check_small.py) compares direct spin diagonalization, partial traces and passive rearrangements with the fermionic update for every occupation label, every allowed prefix and every record at $N=4,8$. Run `python3 -I check_small.py` with NumPy available. The finite test checks signs, probabilities, spectra and (1)–(2). The thermodynamic result relies on the estimates above.

Background includes the [many-copy passive-energy argument of Alicki and Fannes](https://arxiv.org/abs/1211.1209), [Ising eigenstate entanglement](https://arxiv.org/abs/1808.08963), [Gaussian projected ensembles](https://arxiv.org/abs/2610.01209) and [information thermodynamics under locality conditions](https://arxiv.org/abs/2611.16329). The estimates here use the fixed measurement, mode basis and open boundaries of the proposal. No random-state or thermalization conjecture is assumed.
