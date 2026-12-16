# A protected analog anneal with continuous syndrome cooling

Denis Titov · Independent researcher

## 1. Guarantee and control model

Consider an arbitrary time-dependent logical Hamiltonian
$$
 H(t)=\sum_a h_a(t),\qquad 0\le t\le T
$$
on $n$ qubits, with terms on at most a fixed $k$ qubits. The initial logical state is $|+\rangle^{\otimes n}$ and the final measurement is in the computational basis. For example, continuously change a transverse driver into a classical bounded-body optimization Hamiltonian. The schedule need not be gapped. The reference law $P$ is that of the specified finite-time **ideal** evolution, including its diabatic errors. For a task whose ideal success is at least $s$, a total variation error $\delta$ suffices for physical success at least $s-\delta$.

Use one odd-length block of $m$ spins per logical qubit. The native controls allowed here are time-dependent Hamiltonian terms on at most $k$ blocks and engineered Lindblad jumps on one block. Each cooling jump makes one physical Pauli change conditioned on the block syndrome. All are applied concurrently. There are no syndrome readouts or feedback decisions during the anneal. The computation is performed directly by the scheduled analog Hamiltonian, with no digital time steps.

**Theorem.** Fix $b\ge1$, a positive rate $\kappa$, and a bounded ratio $\kappa_+/\kappa\ge1$. Put
$$
 c_b=(2b+1)\exp(b/2),\quad A_b=2c_b^2,\quad
 a=\kappa(1-\exp(-1)),\qquad \lambda_*=\frac{a}{256 A_b}.
$$
For any $\lambda\le\lambda_*$ the construction below, starting from an arbitrary physical state, gives the bound
$$
 d_{\rm TV}(P_{\rm out},P)
 \le \sqrt{n\exp(-m/128)} + n\exp(-m/128)
    + 2 n m T(\lambda+3\kappa_+)\exp(-m/128)
    + n(64\exp(1)p)^{m/64} + \zeta .                              \tag{1}
$$
Here $m$ is sufficiently large with $m\ge128b$, $p<1/(64\exp(1))$ is the readout fault bound, and $\zeta$ is a separate integrated error budget for remaining controls. The constant 2 in the middle term is conservative. For fixed rates and a readout margin, choose $\zeta\le\delta/4$ and an odd
$$
 m=O_b\!\left(1+\log\frac{n(1+\kappa T)}{\delta}\right)
$$
large enough to make (1) at most $\delta$. There are $nm$ physical spins and the physical evolution lasts $T+(\log 256)/a$. Control weight grows logarithmically, with a potentially large polynomial expense in the number and precision of programmable coefficients, specified in [resources.md](resources.md).

The constant threshold is for bounded-support physical errors and specified imperfections in the cooling. An arbitrary error acting directly as a logical operator has **no** constant tolerance in this theorem. We assume access to collective controls and engineered dissipation. This is not a threshold for every physical component of a two-body device.

## 2. Noise assumptions

Use the convention $\mathcal D[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2$. During initialization and computation allow the following.

1. A joint quantum bath of any finite dimension, with arbitrary bath-only evolution and initially arbitrary correlations. Extra terms in the joint evolution can be Hamiltonians $K_\nu$ or jumps $L_\nu$ acting on the bath and on at most $b$ physical spins each, possibly in different blocks. Coefficients may vary with time. For each block $j$ at every time require
$$
 \sum_{\nu\ {\rm touching}\ j}\|K_\nu\|
 +\sum_{\nu\ {\rm touching}\ j}\|L_\nu\|^2\le\lambda m.             \tag{2}
$$
Use separate index lists for Hamiltonians and jumps. The evolution on system and bath is a time-local completely positive trace-preserving evolution of Lindblad form. All generators are assumed piecewise continuous and bounded in each finite problem. The reduced spin noise need not be Markovian. For example an incident budget $\lambda$ per physical spin suffices, independent of $n,T$. Local dephasing, spin flips, amplitude damping, local coherent drift and bounded shared-bath couplings are included.
2. In (2) one can also use linear combinations of low-weight Paulis multiplied on either side by functions of **current stabilizer syndromes** and bath operators, provided the spin changes are on a fixed set of at most $b$ spins per term. A term can inspect more blocks, which are then counted as touched too. No function of the logical bit is allowed in those selectors. This includes spurious one-site corrections at small rates. The desired cooling channels can independently have nonuniform rates between $\kappa$ and $\kappa_+$ whenever enabled. The two stages use their respective syndrome definitions.
3. Further generator discrepancies, including collective control synthesis errors, are allowed with integrated completely bounded trace norm (diamond norm) at most $\zeta$, relative to some evolution obeying the preceding assumptions. The actual evolution must still be physical. The measurement reports the individual computational outcomes with classical bit flips such that the probability all sites of any specified set $F$ are wrong is at most $p^{|F|}$. This includes independent errors and permits dependence on the measured word if the bound holds conditionally. Classical processing of the reports is reliable.

## 3. A code and two syndrome spaces

Take $m=2r+1$. Choose binary spaces $C_X\subset D\subset\mathbb F_2^m$ of dimensions $r,r+1$, respectively, with both $D$ and $C_X^\perp$ of minimum distance greater than $m/12$. A uniform nested flag works with positive probability for large $m$. Each of these two spaces is marginally a uniform $(r+1)$-plane. A fixed nonzero word belongs with probability $(2^{r+1}-1)/(2^m-1)<2^{-r}$. The expected total number of bad words is at most $2^{1-r+m H_2(1/12)}<1$ eventually, using binary entropy $H_2(1/12)<1/2$. [Resources](resources.md) includes deterministic selection.

Use the [CSS construction](https://arxiv.org/abs/quant-ph/9512032) with checks $X(v)$ for a basis of $C_X$ and $Z(w)$ for a basis of $D^\perp$. Codewords are uniform superpositions of $C_X$ and of its other coset in $D$. Thus the encoded plus state is uniform on $D$. A Pauli commuting with all checks has binary $X$ and $Z$ components in $D$ and $C_X^\perp$ respectively. Every nonidentity Pauli up to phase in this centralizer, **including** a nontrivial stabilizer, has weight greater than $m/12$.

Use two stages.

* During preparation add the logical $X$ check, using the other coset representative. The common positive line is the encoded plus state. Sectors of the enlarged syndrome have dimension one.
* During the anneal omit that check. Each syndrome sector is two-dimensional. For each syndrome $s$ choose a minimum-weight Pauli $E_s$ carrying the code space to that sector, fixing ties and an overall phase. The encoding map $V$ on a logical qubit and a syndrome register takes $|z\rangle|s\rangle$ to $E_s|z_L\rangle$. It is unitary onto the physical block. Syndrome projectors are written $\Pi_s$. The analogous one-dimensional convention applies during preparation.

In each stage put $w(s)=\mathrm{wt}(E_s)$ for that stage's representatives, including $w(0)=0$, and $w=\sum_s w(s)\Pi_s$. Syndromes add by XOR. A weight-$j$ Pauli changes this distance by at most $j$, by using it to carry representatives in either direction.

## 4. Cooling and the analog path

For each site $i$ and each nonidentity single-site Pauli $P_i$, apply the jump
$$
 J_{iP}=P_i\sum_{s:(E_s)_i=P_i}\sqrt{\kappa_{iP}(s,t)}\ \Pi_s,
 \qquad \kappa\le\kappa_{iP}(s,t)\le\kappa_+ .                      \tag{3}
$$
The identity factor has no jump. Acting on an enabled syndrome, the flip reduces the representative weight by exactly one. The obvious candidate shortens by one and the triangle bound excludes a larger decrease. Translation of the syndrome by a fixed Pauli is a bijection. Thus (3) does not create off-diagonal terms in the adjoint evolution of any function of $w$. There are $w(s)$ enabled jumps on syndrome $s$. This is a tailored error-reducing decoder. A transition is conditional on a whole block even though it changes one site.

Prepare using the first set of jumps for $(\log 256)/a$ with no required Hamiltonian. Then switch to the second set, and evolve with
$$
 \widehat H(t)=\mathcal V\big(H(t)\otimes I_{\rm synd}\big)\mathcal V^\dagger,\qquad
 \mathcal V=\bigotimes_{j=1}^n V_j
$$
with tensor factors regrouped. No physical decoding or re-encoding is performed at the switch. Optional diagonal functions of the current syndromes, such as a positive cost for each violated check, commute with all logical observables in the corresponding stage and with all the weights. This lift is the protected-Hamiltonian principle of [Young, Sarovar and Blume-Kohout](https://arxiv.org/abs/1307.5893), related to [error-transparent evolution](https://arxiv.org/abs/1210.8007). The statement to be proved is a quantitative finite-time error bound for the combination with the specified cooling and noise.

See [proof.md](proof.md) for the complete bound, [resources.md](resources.md) for controls, precision and a failure example, and [log.md](log.md) for checks.
