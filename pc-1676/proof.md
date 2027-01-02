# When an entropy clock gives modular dynamics: a two-order test and an interacting limit

Denis Titov · [PC-1676](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1676)

**Answer.** Yes. The clock must see a finite entropy change on the observation scale, and the dynamics in the resulting time must have the appropriate balance between the two orders of correlation. These are separate requirements. I give a necessary and sufficient real-time criterion in a fixed faithful representation, without assuming a limiting group or choosing a phase Hamiltonian. A closed family realizes the nontrivial limit even as both the exchange rate and the departure from the limiting state vanish. Its diagonal pair interaction yields the modular law exactly in the Gibbs case. Other faithful states can give a nontrivial but nonmodular limit.

## 1. Clock, comparison and scale

On an increasing reference branch, [Barontini, Eq. (3)](https://doi.org/10.1103/1h9j-df4k) gives, after centering,

$$
 t=\tau_n(\phi)=\sigma [S_n(\phi)-S_n(0)]/k_B,\qquad \sigma>0.
$$

Use a two-sided monotone branch whose images eventually contain every compact real interval, and use its inverse to label the observables. This is the convention for convergence to the whole real modular flow. A one-sided observation can instead restrict any such limit. On a noninjective clock a single-valued observable requires agreement on its fibers, or asymptotically vanishing differences there in the chosen topology if allowing an asymptotic readout. A repeated reference value on a turning trajectory alone does not define a branch.

If $|\tau_n'|\le r_n\to0$, then $|\phi_n(t)|\ge |t|/r_n$ at a fixed nonzero reading. Bounded reference windows collapse. On the available branches the positive and negative excursions relative to the origin must both grow without bound to realize the whole group. No fixed finite entropy range can do that. Uniform convergence to one entropy value precludes even a fixed nonzero reading. Such convergence follows, for example, from uniform convergence of fixed-dimensional states and a fixed continuous entropy functional. In §3 the readout is extensive, with fixed local resolution. The clock unit is never made singular.

Take the limiting faithful normal state $\omega$ on the **same** observed von Neumann algebra $M$ in its cyclic separating representation on $\mathcal H$ with vector $\Omega$. Write $\Delta$ for its modular operator. I use $\sigma^\omega_s(B)=\Delta^{is}B\Delta^{-is}$, allowing a fixed real calibration $\kappa\ne0$, including the opposite sign convention of [Connes–Rovelli](https://arxiv.org/abs/gr-qc/9406019). The question concerns observable evolution, not just stationarity of the state.

Let $\Phi_n(t):M\to B(\mathcal H)$ be the normal unital completely positive observed maps at the clock readings, $\Phi_n(0)B=B$, with measurable matrix elements. They may be restrictions of closed Heisenberg evolutions, so at finite $n$ an image can involve the unobserved sector. If the maps already take values in $M$, one test below is automatic. Extend outside the available windows by the identity, which will not affect any limit. The comparison uses a fixed representation throughout. Convergence of states to $\omega$ where stipulated is checked separately.

## 2. A real-time equivalence

Let $G(z)=\pi^{-1/2}e^{-z^2}$. Use inner products linear in the second argument. For every $A,B\in M$ put
$$
 F_n(t)=\langle\Omega,A^*\Phi_n(t)(B)\Omega\rangle,\qquad
 R_n(t)=\langle\Omega,\Phi_n(t)(B) A^*\Omega\rangle .
$$

**Theorem.** The convergence $\Phi_n(t)(B)\to\sigma^\omega_{\kappa t}(B)$ pointwise in $B$, strong-star uniformly on every compact time interval, is equivalent to all three tests:

1. Scalar matrix elements of each $\Phi_n(t)(B)$ are asymptotically equicontinuous on compacts. For each compact interval and each matrix element, the limsup in $n$ of its modulus of continuity at distance $h$ tends to zero with $h$.
2. For every fixed real $t$, $B\in M$ and $D\in M'$, the commutators $[\Phi_n(t)(B),D]$ tend weakly to zero.
3. For all $A,B$ and all real shifts $a$ in a fixed dense set,
$$
 \int_{\mathbb R}G(t-a)R_n(t)\,dt -
 \int_{\mathbb R}G(t-a+i/\kappa)F_n(t)\,dt \longrightarrow 0 . \tag{1}
$$

Only correlations at real clock readings are used. The analytic continuation in the weight is prescribed. The criterion need not be numerically well conditioned at small $|\kappa|$. It requires tests of the actual dynamics, not just the entropy record. A nontrivial modular limit exists in this convention exactly when the clock coverage holds, the tests hold for a common calibration, and $\omega$ is nontracial.

**Necessity.** Compact-uniform convergence and continuity of the modular flow give 1 and 2. To check (1), for $Y\in M$ use the closed Tomita operator $S=J\Delta^{1/2}$, $S Y\Omega=Y^*\Omega$. Then
$$
 \langle\Omega,Y A^*\Omega\rangle
 =\langle S Y\Omega,S A\Omega\rangle
 =\langle\Delta^{1/2} A\Omega,\Delta^{1/2}Y\Omega\rangle . \tag{2}
$$
For the modular orbit $Y\Omega=\Delta^{i\kappa t}B\Omega$. In the spectral variable $x=\log\Delta$, reversal thus multiplies the spectral measure for $F$ by $e^x$. Both measures have finite total variation by Cauchy–Schwarz in the vector and form domains. Integrating $e^{i\kappa t x}$ against $G(t-a+i/\kappa)$ gives $e^x e^{i\kappa a x-(\kappa x)^2/4}$, exactly the required factor. The integrals pass to the limit by uniform boundedness and Gaussian tails.

**Sufficiency.** From any subnet with indices tending to infinity, extract a subnet converging weakly for every $B,t$, using the product of compact weak-operator balls. Test 1 and a finite mesh give continuity of the limiting matrix elements and uniform convergence on compact intervals for each of them. Denote the limit by $X_t(B)$. By 2 and the bicommutant theorem it belongs to $M$. We have $X_0(B)=B$. No group property or normality of the limiting maps has been used.

For fixed $B$ let $Y_z=\int G(t-z)X_t(B)\,dt\in M$ as a weak integral. It is entire, by differentiation of the Gaussian under the uniform bound, and $\|Y_z\|\le\|B\|e^{(\operatorname{Im}z)^2}$. Pass (1) to the limit first on compact intervals and then by uniform tail bounds. Continuity in the shift extends it to every real $a$. Thus (2) yields
$$
 \langle\Delta^{1/2}A\Omega,\Delta^{1/2}Y_a\Omega\rangle
 =\langle A\Omega,Y_{a-i/\kappa}\Omega\rangle .
$$
The vectors $M\Omega$ are a core for $\Delta^{1/2}$ by the definition of the closure of $S$. The definition of the adjoint therefore gives $Y_a\Omega\in\operatorname{Dom}\Delta$ and $\Delta Y_a\Omega=Y_{a-i/\kappa}\Omega$.

Let $E_j$ be the spectral projection of $\log\Delta$ onto $[-j,j]$. After projection the last equation extends to complex $a$ by analyticity since $\Delta E_j$ is bounded. Consequently
$$
 z\longmapsto \Delta^{-i\kappa z} E_j Y_z\Omega
$$
is entire and has period $i/\kappa$. It is bounded on a horizontal strip of one period by the Gaussian bound and the bounded spectral interval. Liouville applied to scalar products makes it a constant vector $v_j$. Thus the Gaussian convolution of $E_j X_t(B)\Omega$ equals $\Delta^{i\kappa t}v_j$. This is the convolution of $\Delta^{i\kappa t}w_j$ with $w_j=\exp((\kappa\log\Delta)^2/4)v_j$ on the cutoff. Convolution by $G$ is injective on bounded continuous scalar functions: Fourier transform as tempered distributions and divide the nowhere-zero multiplier locally on each compactly supported smooth test. Hence $E_j X_t(B)\Omega=\Delta^{i\kappa t}w_j$ for all real $t$. At zero $w_j=E_j B\Omega$. Letting $j$ grow and using separation of $\Omega$ proves $X_t(B)=\sigma^\omega_{\kappa t}(B)$.

Every cluster limit is the same, so we have compact-uniform weak convergence for all fixed matrix elements. For $\xi\in\mathcal H$ use Kadison–Schwarz,
$$
 \|\Phi_n(t)(B)\xi\|^2\le\langle\xi,\Phi_n(t)(B^*B)\xi\rangle .
$$
The right side tends uniformly to the squared norm of the target vector because that map is multiplicative. In the cross term against the target vector use a finite norm net of its continuous path on the compact interval. Expanding the squared difference now gives uniform strong convergence. Apply this also to $B^*$. Finally the modular group is trivial iff the state is tracial, by (2) and the Tomita core (a trace makes $S$ isometric). ∎

## 3. Closed interacting trajectories with a readable internal reference

Use infinitely many pairs of qutrits in the incomplete tensor product based on
$\psi=\sum_{i=0}^2\sqrt{p_i}|ii\rangle$, with $p_i>0$, $\sum p_i=1$, $p_0>p_1$. Let $\Omega$ be the reference product and $M$ the weak closure of the first-member matrices of finite support. Both the first and the second members generate a dense finite-excitation space from $\Omega$, so it is cyclic and separating. The limiting observed state $\omega$ is the product of $\rho=\operatorname{diag}(p_i)$. Its modular action on local matrices is conjugation by the product of $\rho^{it}$. Indeed the product of $(\rho\otimes\rho^{-1})^{it}$ fixes each reference vector and gives the finite-pair modular unitaries. Finite-excitation subspaces exhaust the space and reduce this unitary group. The local Tomita operation is the corresponding finite product on this core (local matrices also approximate $M$ strongly-star on bounded sets).

Write $h=\operatorname{diag}(0,1,2)$, $m=\operatorname{Tr}\rho h$, and use a prime for second members. Define a Hermitian $k$ by $-ik|00\rangle=|11\rangle$, $-ik|11\rangle=-|00\rangle$, zero elsewhere. Let $r$ perform the same rotation on the single first-member levels 0 and 1. In reference units the closed generator is $\epsilon_N G_N$ with $\epsilon_N>0$ tending to zero and
$$
 G_N=-N^{-1}\sum_{1\le a<b\le N}(h_a h_b-h'_a h'_b)
       +N^{-1}\sum_{a\le N} k_a+N^{-1/2}r_{N+1}.
$$
Use the trajectory $\exp(-isG_N)$, $s=\epsilon_N\phi$, $|s|\le N^{1/3}$. The last observed site reads the trajectory coordinate internally. Its $|0\rangle\langle1|+|1\rangle\langle0|$ mean is $(p_0-p_1)\sin(2s/\sqrt N)$. Thus $\phi$ is recovered by the principal arcsine and the specified scale on this branch for large $N$. This is an ensemble readout, with no uniform finite-shot precision claimed. It is independent of the extensive entropy measurement. The reference site changes no entropy.

The diagonal interaction annihilates the entire paired-configuration subspace, invariant under the $k_a$. Hence on $\Omega$ the first $N$ pairs rotate independently by $z=s/N$. Their observed probabilities are
$$
 p(z)=((\sqrt{p_0}\cos z-\sqrt{p_1}\sin z)^2,
       (\sqrt{p_0}\sin z+\sqrt{p_1}\cos z)^2,p_2).
$$
Use the measured distribution of the first $N$ observed occupations, tracing out the partners and ignoring the reference and spectators. The entropy is $S_N=k_B N H(p(z))$ with natural-log Shannon entropy, also the reduced von Neumann entropy here. This is a specified coarse graining of a closed pure state. The entropy clock reads
$$
 t_N(s)=\sigma N[H(p(s/N))-H(p)],\quad
 c=2\sigma\sqrt{p_0p_1}\log(p_0/p_1)>0 .
$$
Taylor expansion gives $t_N(s)=cs+O(s^2/N)$ and $t_N'(s)=c+O(|s|/N)$ uniformly on the branch. The rate in $\phi$ thus vanishes uniformly, the images exhaust the real line, and $s_N(t)\to t/c$ uniformly on fixed compacts. The state vector differs from $\Omega$ by $O(|s|/\sqrt N)$ by the product overlap and the single reference rotation. This tends to zero even on the growing windows. No scalar phase affects this estimate as the rotation means vanish.

## 4. The observed dynamics and its calibration

On finite excitations let $Q=\sum_a(h_a-h'_a)$, with the sum eventually zero on the tail termwise. Its group is a well-defined product of reference-preserving unitaries. I claim $G_N\to-mQ$ on this core with error $O_\xi(N^{-1/2})$.

For excitations supported on the first $l$ pairs, all tail-tail diagonal differences vanish. The internal terms contribute $O_l(N^{-1})$. Across the cut the two tail sums agree on the paired reference. Their common sum divided by $N$ differs from $m$ there by $O_l(N^{-1/2})$ in vector norm by the product variance. This leaves $-m\sum_{a\le l}(h_a-h'_a)$. The tail $k_a$ vectors are mutually orthogonal since their means vanish, so their normalized sum is $O(N^{-1/2})$. The reference rotation has the same bound. All estimates hold uniformly on the unit ball of this fixed finite core subspace, invariant under the limiting group. Duhamel on that space, then density and unitarity, give strong convergence of both unitaries and adjoints uniformly on compact $s$ intervals.

Consequently the full closed Heisenberg images of every $B\in M$ at the clock readings converge strong-star uniformly on compacts to
$$
 B\longmapsto e^{-i(m/c)tQ}B e^{i(m/c)tQ}.
$$
For products of strongly converging factors the uniform statement follows by the same compact-vector-net argument as in §2. The limit preserves $M$. Comparing the three local matrix units gives modularity for a common constant **iff**
$$
 p_i\propto e^{-\beta h_i},\qquad \beta=\log(p_0/p_1),\qquad \kappa=m/(c\beta).
$$
Equivalently $p_1^2=p_0p_2$. Thus $(4,2,1)/7$ works, while $(1/2,1/3,1/6)$ fails despite the same type of nondegenerate clock. Removing the diagonal interaction entirely leaves **exactly the same entropy and reference curves** but gives identity dynamics in the limit. Even a perfect entropy record cannot choose between them.

**Scope and attribution.** [Qingyun Qian, #6659](https://github.com/QingyunQian/OpenProblemHunter/blob/28d65362a5619d03d900f4eb9770a1c540eae474/problems/PC-001676-result/proof.md) already gave rotating pairs, an extensive readout and an example with a prescribed modular phase. I retain the pair-clock idea. The two-order criterion applies without a prescribed generator or limiting automorphism hypothesis. Here an interaction independent of the probabilities produces the phase in a limit and can also miss it. The argument uses standard Tomita–Takesaki theory, the modular correlation identity, and Gaussian smoothing. No universality for all coarse grainings or inference about the specific cold-atom apparatus is intended. [Checks](check.py) illustrate the signs, clock inversion and successful and failed calibrations.
