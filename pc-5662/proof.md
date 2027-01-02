# Identical component norms with conserved streams and with high-order scrambling

Denis Titov · [PC-5662](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5662)

## 1. Statement and meaning of the comparison

Here is a counterexample to using the proposed width as a general discriminator in local circuits. The two dynamical criteria in this result are explicit.

* On the regular side we use an interacting, exactly solvable streaming circuit with infinitely many independent commuting finite-range conservation laws in the thermodynamic limit. Scattering is diagonal in transported labels. We allow three-label phase collisions. A separate two-body example is given below.
* On the mixing side we use random circuits approaching Haar moments in diamond norm to increasing order. We also prove exponentially small fixed Pauli out-of-time-order correlators with exponentially high probability. These are operational scrambling properties. We make no inference about spectral level statistics or a particular autonomous Hamiltonian.

Take $N$ divisible by four and coprime to three, tending to infinity. Each open-chain site contains four qubits ($d=16$). Use the same probe $X$ on the first qubit of site $N/2$, the cut after that site, and a common nearest-neighbor depth $\Theta(N^2)$ specified below. Use $\langle A,B\rangle=\operatorname{Tr}(A^\dagger B)/\dim$ on each side. Count each nonzero Schmidt term once. For definiteness at ties one may project the ordered Pauli basis into each left singular subspace and use Gram–Schmidt skipping zero residuals, pairing on the right by the coefficient matrix.

**Theorem.** For the regular circuit at almost every choice of its fixed couplings, and for the random circuit with probability $1-\exp(-\Omega(N))$, the positive Schmidt spectrum is simple and

$$
 \text{empirical law of }\|A_i\otimes B_i\|_\infty=\delta_1,\qquad
 \#\{i:\lambda_i>0\}=\exp(\Theta(N)).
$$

In both cases the second Rényi entropy $-\log\sum_i\lambda_i^4$ is at least a positive constant times $N$ with exponentially high probability under the coupling distributions below. Thus the median is exactly one and **every** interquantile width is exactly zero on these events. The same comparison holds almost surely eventually along the size sequence by summability. If desired one can condition the random ensemble on the good events and retain the high-order additive design conclusion.

The reason is elementary. A real linear combination $\sum_b c_b P_b\otimes Q_b$ of Pauli products in which the unsigned $P_b$ are all different and the unsigned $Q_b$ are all different is already a Schmidt expansion after moving signs into the factors. All its normalized factors are unitaries. Local unitary conjugations on either side preserve that property. For a simple spectrum the paired factors are fixed up to phases.

## 2. A reflected streaming circuit

Write the on-site qubits as $a^+,a^-,b^+,b^-$. For either species unfold the two tracks onto labels $1,\ldots,2N$ with $+$ at site $j$ labelled $j$ and $-$ there labelled $2N+1-j$. Arithmetic on these labels is cyclic. A unit advance moves each qubit one step along this word, reflecting at the physical ends. Swap each plus register with the minus register immediately to its right, then exchange the two registers at every site. The intersite swaps can be split by bond parity.

One Heisenberg step sends $O$ to $DP O P^\dagger D^\dagger$. Here $P$ advances the $a$ tracks once and the $b$ tracks twice. After streaming, apply

$$
 D=\prod_{j=1}^{N-1}\exp(i\theta_j Z_{a^+,j} Z_{b^+,j} Z_{b^-,j}).
$$

Take independent $\theta_j$ uniform on $[0,\pi)$, sampled once and frozen. The two species use disjoint qubits in the same cells. All gates have bounded physical range and the step has constant depth. With one label fixed in the $Z$ basis the phase entangles the other two plus superpositions for generic angles. In the moving frame all collisions commute even at repeated encounters. The full evolution of a computational basis configuration is an explicit translation of each word times the product of its phases.

For each species $u$ the charges $\sum_{v=1}^{2N} Z_{u,v}Z_{u,v+r}$, $1\le r<N$, commute with the step and each other. They are independent by Pauli orthogonality. Each term has physical range at most $r$ even across a reflection. Products of more labels and their translates give further conserved sums. This is the sense of integrability used for this example. No assumption about a Yang–Baxter representation for a three-body gate is needed.

### Exact routing and the spectrum

Take $K=N$ and $T=2KN+N/4$ steps. A positive slow flip starting at $N/2$ ends at $3N/4$, strictly to the right of the cut. It visits plus position $j$ at steps $r\equiv j-N/2\pmod{2N}$, hence $m_j=K$ or $K+1$ times. Conjugating an anticommuting $X$ by a phase $\exp(i\theta G)$ multiplies it on the left by $\exp(2i\theta G)$. All decorations here are diagonal. At final time the two fast labels from such a visit are

$$
 f_j\equiv j+2(T-r)\equiv 3N/2-j,\qquad
 g_j\equiv 2N+1-j+2(T-r)\equiv 3N/2+1-3j \pmod{2N}.
$$

Consequently repeated visits at $j$ use the identical final triple. Write $a$ for the final slow qubit. The evolved operator is exactly

$$
 \left[\prod_{j=1}^{N-1}
 e^{2i m_j\theta_j Z_a Z_{b,f_j} Z_{b,g_j}}\right]X_a .
$$

Every $f_j$ is on the right, and they are distinct. The $g_j$ are distinct since $3$ is invertible modulo $2N$. Fold back to the physical chain. A label belongs to the left exactly in $[1,N/2]\cup[3N/2+1,2N]$. Substitution gives the set of crossing sites

$$
 J=\{j:N<3j\le2N\},\qquad |J|=\lfloor2N/3\rfloor-\lfloor N/3\rfloor.
$$

Noncrossing phases can be stripped off by a unitary conjugation on the right using the original angles $m_j\theta_j$. This remains true even when a noncrossing gate overlaps a crossing one, since the phases commute.

Expand the remaining product by subsets $S\subseteq J$. The left Pauli labels record exactly the selected $g_j$ and the right labels record exactly the selected $f_j$, besides a common flip changing between $X$ and $Y$ up to signs. Thus all left factors and all right factors are orthogonal within their halves. With $v_j=2m_j\theta_j$ the Schmidt values are

$$
 \lambda_S=\prod_{j\in S}|\sin v_j|\prod_{j\in J\setminus S}|\cos v_j|.
$$

They are positive and pairwise distinct almost surely, by conditioning on a coordinate in the symmetric difference. The angles modulo $\pi$ are independent uniform. Hence $\mathbb E\sum_S\lambda_S^4=(3/4)^{|J|}$. Markov's inequality proves the asserted entropy bound. One can sample the frozen angles as the initial segments of one infinite independent sequence. No independence across different chain lengths is required.

### Two-body variant

For a narrower elastic example replace the phases by $\exp(i\theta_j Z_{a^+,j}Z_{b^+,j})$ on **all** sites. Take $\theta_j=\pi/4$ for $j<N$ and $\theta_N/\pi$ irrational. The last fast plus endpoint $f_N=N/2$ is on the left. All other $f_j$ are on the right and their phases can be removed by right conjugation. Precisely two different positive Schmidt values remain, $|\cos(2K\theta_N)|,|\sin(2K\theta_N)|$, again with unitary factors. This gives the same median and width with only two-body scattering. The exponential rank assertion on the regular side concerns the preceding three-body model.

## 3. A highly mixing ensemble

Let $n=4N$ be the number of qubits, $k=N$, and take independent uniform $n$-qubit Cliffords $C_0,\ldots,C_k$, understood projectively. Apply the action $O\mapsto U O U^\dagger$ with

$$
 U=C_k R_k C_{k-1}\cdots C_1 R_1 C_0,\qquad
 R_i=\exp(i(\alpha_i+\delta_i)Z_1).
$$

The $\alpha_i$ are independent uniform on $\{0,\pi/8,-\pi/8\}$. The independent $\delta_i$ are uniform on $[-e^{-N},e^{-N}]$, independent of all the rest. They only serve to resolve ties. The axis can be any fixed physical qubit.

**Local depth.** The Clifford synthesis on a line in [Maslov, p. 5](https://arxiv.org/pdf/quant-ph/0703211) uses linear depth without ancillary qubits. A qubit layer on the line takes bounded site depth by grouping four successive qubits per cell and separating adjacent bonds by parity. Implement each Clifford in a common linear budget. Thus the circuit takes $O(N^2)$ site layers. For an explicit common clock one can use $10000N^2$ layers for both models for all sufficiently large $N$, filling unused slots with identities (the line bound of $30n+O(1)$ for general two-qubit gates and a factor of three for grouping suffice). The probability law of these local gates is correlated. No independence of individual nearest-neighbor gates is assumed.

**Moment mixing.** Without the jitters this is the ensemble of [Haferkamp et al., Definition 2 and Theorem 1](https://arxiv.org/pdf/2002.09524) with the non-Clifford $e^{i\pi Z/8}$ and an extra independent Clifford on the right. Right multiplication preserves the Haar comparison by contraction. Set $t=\lfloor N^{1/8}\rfloor$ and $\epsilon=\exp(-N^{1/4})$. Their conditions $k\ge C_1\log^2(t)(t^4+t\log(1/\epsilon))$ and $n\ge C_2t^2$ hold for all sufficiently large $N$. Telescoping the rotation differences changes $U$ by at most $ke^{-N}$ in operator norm. Tensoring and conjugating therefore gives

$$
 \|\mathbb E\,\mathrm{Ad}_{U^{\otimes t}}-
 \mathbb E_{\rm Haar}\,\mathrm{Ad}_{U^{\otimes t}}\|_\diamond
 \le \epsilon+2tk e^{-N}.
$$

This additive estimate alone would not control an unweighted statistic of tiny Schmidt terms. We next determine the factors directly.

### Random Pauli directions

Put $D_i=C_{i-1}\cdots C_0$ for $1\le i\le k+1$. The change of variables from the $C$'s is bijective and the $D_i$ are independent uniform Cliffords. Move all Cliffords left. Apart from the independent final $D_{k+1}$ the circuit now acts by successive rotations around $D_i^\dagger Z_1D_i$. Modulo signs these axes are independent uniform nonzero Pauli labels $v_i$ in $\mathbb F_2^{2n}$ by transitivity (local Cliffords, CNOTs and swaps suffice).

The two local-circuit families can use the same convention for the direction of time by implementing the adjoints of the stated conjugating unitaries as Schrödinger gates.

An axis that commutes with a Pauli leaves it alone. For an anticommuting label $p$ it produces two labels $p,p+v_i$ with coefficient multipliers of absolute values $|\cos 2(\alpha_i+\delta_i)|,|\sin 2(\alpha_i+\delta_i)|$. Thus for any initial nonidentity Pauli $P$ the support before the last Clifford lies in the affine translate of $W=\operatorname{span}(v_1,\ldots,v_k)$ by its initial label.

The chance of any dependent new axis is at most $\sum_{i=1}^k 2^{i-1}/(2^{2n}-1)$. On independence distinct branches never merge. For any two paths ending at distinct labels, condition on the axes and the angles except at their first split. The ratio of their absolute coefficients is a nonzero constant times an absolute tangent or cotangent at that angle. Hence there are no ties or zero factors almost surely.

After the final Clifford, each nonzero difference in $W$ has a uniform nonzero image. The probability that its projection vanishes on a specified half is $(2^n-1)/(2^{2n}-1)$ since each half has $n/2$ qubits. The union bound for both halves is at most

$$
 2(2^k-1)/(2^n+1).
$$

Outside this event every pair of distinct labels differs on **both** halves, simultaneously for all Pauli probes. This establishes the asserted unit norms. The union bound also explains why the conclusion is not a claim about Haar-typical singular vectors.

### Growth in the number of appreciable terms

Write $H_j=\sum_p |c_{p,j}|^4$ for the Pauli coefficients after $j$ rotations in the moving frame. Always $H_j\le1$ by normalized Hilbert–Schmidt norm. Let $B_j$ denote independence of the first $j$ axes. On $B_j$, splitting multiplies the fourth-power contribution by

$$
 \cos^4(2\theta)+\sin^4(2\theta)=1-\tfrac12\sin^2(4\theta).
$$

For either nonzero base angle and all sufficiently large $N$ this is at most $2/3$. A fresh uniform nonzero axis anticommutes with each fixed nonidentity label with probability $2^{2n-1}/(2^{2n}-1)>1/2$. There is no identity coefficient since the probe is traceless.

For clarity, take the conditional expectation **before** imposing independence on the fresh axis. Use the no-merging formula for each old coefficient, extending that nonnegative sum to every fresh axis. On a failed independence test the quantity $H_j\mathbf 1_{B_j}$ is zero, so the extension is an upper bound there too. We get

$$
 \mathbb E[H_j\mathbf 1_{B_j}]\le
 (1-\tfrac12\cdot\tfrac23\cdot\tfrac13)\mathbb E[H_{j-1}\mathbf 1_{B_{j-1}}].
$$

It follows that $\mathbb E H_k\le(8/9)^k+2^k/(2^{2n}-1)$. The last Clifford preserves this sum. Markov's inequality with threshold $(8/9)^{k/2}$ and the two projection tests give the Rényi assertion. The rank lies between $1/H_k$ and $2^k$ on that event.

### Independent scrambling diagnostic

For any fixed nonidentity Pauli test $Q$ let $O=UPU^\dagger$ and use $F=2^{-n}\operatorname{Tr}(OQOQ)$. Conditional on the expansion before the last Clifford,

$$
 F=\sum_p |c_{p,k}|^2\chi_Q(D_{k+1}p),
$$

where the Clifford acts on labels and $\chi_Q$ is the commutation sign. By character orthogonality this sign averages to $-1/(2^{2n}-1)$ on nonzero labels. For two distinct labels the product of the two signs is the sign on their nonzero difference. Thus
$$
 \mathbb E(F^2\mid\text{expansion})=H_k-(1-H_k)/(2^{2n}-1)\le H_k .
$$

This proves exponential decay of the second moment and, by Markov, exponentially high probability of exponentially small $|F|$, even simultaneously for polynomially many fixed probe/test pairs. In the conserved-stream circuit all initial $Z$ labels propagate exactly and have $|F|=1$ against every Pauli test. Even for our specified $X$ probe one can use a fixed single-site $Z$ test, which commutes or anticommutes with the evolved flip. Thus this diagnostic separates the examples where the widths coincide.

Conditioning on the good events changes the averaged moment channel in diamond norm by at most twice their failure probability, by convex decomposition and unit diamond norm of channels. The conditioning is optional.

## 4. Relation to earlier work and limits

The comparison is for the local-circuit alternative of [PC-5662](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5662). It does not predict the widths in the XXZ or kicked Ising chains in [arXiv:2603.05656, Fig. 2 and Appendix C](https://arxiv.org/pdf/2603.05656). In particular additive designs need not have random-matrix level spacings, and the regular model need not be Bethe solvable. The explicit properties above specify the scope of this counterexample.

* [#7028](https://github.com/OpenRSI-Foundation/physics-commons/issues/7028) compares a single Pauli string with rank one, and points out the OTOC variance issue for Clifford evolution. Here both spectra can be simple with extensive Rényi entropy and the random circuit has vanishing OTOC second moment.
* [#7524](https://github.com/OpenRSI-Foundation/physics-commons/issues/7524) holds the Schmidt values fixed while varying the norms in two engineered circuits. Here the dynamics are distinguished independently and the component norms agree. We do not match the lists of Schmidt values.
* The streaming idea is related to [Qian and Yu, #4209](https://github.com/OpenRSI-Foundation/physics-commons/issues/4209) and [my earlier #5644](https://github.com/OpenRSI-Foundation/physics-commons/issues/5644) for PC-5665. The new use here is a reflected one-dimensional chain with repeated collisions, simple singular values and separate orthogonality of the factors. The random half-projection argument is independent of that gas construction.
* For context on Pauli coefficients and operator entropy see [arXiv:2501.18679](https://arxiv.org/abs/2501.18679). We need the actual Schmidt factors. The only synthesis and design results used are cited in Section 3.

The [finite tests](check.py) illustrate algebraic identities and include controls where a projection or the simplicity assumption fails. No extrapolation from them is needed.
