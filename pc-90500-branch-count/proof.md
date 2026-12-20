# A typical-branch lower bound for adaptive synthesis of a phase gate

Denis Titov · Independent researcher · PC-90500

## 1. Statement

Use the single-qubit channel, full diamond norm, expected gate cost, almost-sure termination and exact branchwise catalyst return of [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3705). Write $L=\log_2(1/\epsilon)$. Without a catalyst,
$$
 \liminf_{\epsilon\downarrow0}
 \frac{\sup_\theta C_{\varnothing}(\theta,\epsilon)}{L}
 \ \ge\ \frac{25}{63}=0.39682539\ldots . \tag{1}
$$
This also bounds the requested limsup from below. For any fixed pure bank $B$ on $b$ qubits replace the right side by $25/(63e_B)$, where
$$
 K=\mathbb Q(\zeta),\quad \zeta=e^{i\pi/4},\qquad
 W=\operatorname{span}_K\{B_x\},\qquad
 E_B=\{u\in\mathbb C:u W\subseteq W\},\qquad e_B=[E_B:K].
$$
The value is unchanged by rescaling the amplitude vector. A nonzero multiplier acts injectively and hence surjectively on the finite-dimensional $K$-space $W$, so $E_B$ is a field and $e_B$ divides $\dim_K W\le R=2^b$. In particular $e_B=1$ for a bank with all nonzero amplitude ratios in $K$. It is also one for almost every fixed pure bank (Haar measure). A multiplier is algebraic over $K$ because it acts on $W$. Outside a null set the amplitudes are linearly independent over the countable algebraic closure of $K$ in $\mathbb C$. Expressing $uB_x$ in the $K$-span then forces $u\in K$.

The benchmark lower coefficient in [Motlagh and Azad, Appendix B, Theorem 1](https://arxiv.org/abs/2612.13839v1) is $1/(2^{b+1}\log_2(1+\sqrt2))$, about $0.39322$ at $b=0$. Their argument uses a small target angle and an arithmetic lower bound for each nonzero output population. We use the same strategy. The new inputs are a counting bound for high-overlap leaves of adaptive measurements, its use also on conjugate amplitudes, and the field of a returned bank. No upper construction matching (1) is claimed.

## 2. Few high-overlap outcomes

Let $|T\rangle=(|0\rangle+\zeta|1\rangle)/\sqrt2$ and use either $\psi=T^{\otimes t}$ or $\psi=(ZT)^{\otimes t}$. On each site the larger Born probability for an $X$ or $Y$ test is $F=(2+\sqrt2)/4$ and for $Z$ it is $1/2$. Put
$$
 f=-\log_2 F,\quad a=6/25,\quad \alpha=1/47,\quad Z_3=F^3+(1-F)^3=5/8.
$$
Consider any binary adaptive tree measuring independent commuting Pauli operators along each path on $t$ qubits, down to rank-one stabilizer leaves. Leaves may be omitted. Write $p_s=|\langle s|\psi\rangle|^2$. We prove
$$
 p_s\le F^t,\qquad
 F^t\#\{s:p_s\ge 2^{-at}\}\le 2^{-t/500}. \tag{2}
$$
In particular the second estimate counts leaves, so it can be applied when large overlap is tested on one input and probability is charged on another.

Fix a leaf. Let $L_s$ be its stabilizer space modulo signs, of binary dimension $t$. Starting with $J$ empty, append a site whenever the subgroup supported outside $J$ has two independent local Pauli labels there. Every restriction map in this construction is over the binary field. Each addition decreases the dimension of that subgroup by two. At termination put $j=|J|$. The restriction to $J$ has rank $2j$. The subgroup supported on the other $t-j$ sites has rank $t-2j$ and uses at most one Pauli axis per site. Choose that local basis, arbitrarily filling unused sites. Including signs, the subgroup specifies $t-2j$ independent parity conditions, with $2^j$ compatible words $C_s$. Tracing the stabilizer projector over $J$ gives exactly $2^{-j}$ times the diagonal projector on $C_s$, by the Pauli expansion. Thus, by contraction with the product input on the remaining sites,
$$
 p_s\le 2^{-j}\sum_{x\in C_s}P(x)\le 2^{-j}F^{t-2j}, \tag{3}
$$
where $P$ is the product Born law in those bases. Condition on the $j$ free bits of the linear system for the second inequality. The other bits are specified. Since $2F^2>1$, this proves the first part of (2). A high leaf has $j/t\le(a-f)/(1-2f)<\alpha$ for $t>0$.

Fix $J$. Independently preassign a sign at every outside site for **each** of the three axes using the cubed single-site Born probabilities normalized to sum to one. This table is a counting device. It is only evaluated on one axis per outside site for any given leaf. The normalizing sum is $Z_3$ or $1/4$. By convexity of the cube applied to the mean in (3),
$$
 p_s^3\le 2^{-j}\sum_{x\in C_s}P(x)^3
 \le 2^{-j}Z_3^{t-j}\Pr(\text{table compatible with }s). \tag{4}
$$

For a fixed table at most $2^{2j}$ leaves with this $J$ can be compatible. Follow the tree. Record one outcome bit only if the new Pauli restriction to $J$ is independent of all previous restrictions. Otherwise multiply the new query by a known product of previous queries to obtain an operator trivial on $J$ up to sign. The table gives its required eigenvalue by multiplying the indicated local signs, including the known overall Pauli sign. On a compatible leaf this must be correct, since the product belongs to the subgroup used in (3). The new answer follows. This reconstructs even the branch-dependent queries and uses exactly $2j$ bits for these leaves.

Choose the greedy set deterministically for each leaf. Summing (4) over high leaves and using their threshold gives
$$
 F^t\#\{\text{high}\}\le F^t 2^{3at}
 \sum_{j\le\alpha t}\binom tj 2^j Z_3^{t-j}
 \le 2^{t[-f+3a+h_2(\alpha)+\alpha+(1-\alpha)\log_2 Z_3]}.
$$
Here $h_2$ is binary entropy. The exponent in brackets is below $-1/500$. The two strict scalar inequalities are checked by integer arithmetic in [check.py](check.py). The case $t=0$ is immediate.

## 3. Keeping the physical branch weights

Test the protocol on the data input $|+\rangle$, absorbing a final Hadamard so the target has population $\sin^2(\theta/2)$ at bit 1. Fix the entire external random seed, later integrating it out. Refine discarded systems by computational measurements, keeping the bank and data until the final readout. The pure returned bank still factors on each nonzero refinement. For each fixed cost $t$ supply a register of $t$ magic inputs, consuming one per charged gate, and discard paths requesting more or terminating earlier with smaller cost. Injection of $T$ uses a CNOT from data into the resource and a computational measurement of the resource, correcting outcome 1 by $S$. Compose with $S^\dagger$ for $T^\dagger$. All other operations are stabilizer operations. The correction works up to a phase on the whole branch. The argument does not require termination on arbitrary symbolic inputs.

Let $h$ be a refined terminal history before reading the bank and data. At the physical magic input let $A_{hj}$ be the matrix taking the initial bank vector to the unnormalized final bank conditional on data bit $j=0,1$. For bookkeeping, replace the bank by half of a maximally entangled pair of dimension $R$ and retain the other half. Regard the $t$ magic inputs as symbolic qubits. Read data, bank output $y$ and reference $x$ in a fixed order and fixed bases (computational after the stated Hadamard). These additional outcomes are labels only. We take pure stabilizer ancillas, including any mixture labels in the fixed seed. The resulting row on the symbolic register evaluated at $T^{\otimes t}$ is $A_{hj}(y,x)/\sqrt R$.

We give the details of the reduction to trees, since an individual postselection bound would lose the gain in (2).

* Along a path the symbolic state, up to a scalar, is a Clifford encoding of a projection by commuting Pauli constraints on the $t$ inputs with stabilizer ancillas. Conjugate each new measurement back through the encoding. If it anticommutes with a current code stabilizer $G$ (signed to have eigenvalue $+1$), its two outcomes are fair. For measured Pauli $P$, on the current state each projection is $1/\sqrt2$ times the Clifford $(I\pm PG)/\sqrt2$. If it commutes, it is deterministic when already fixed up to sign. Otherwise it adds an independent commuting constraint on the symbolic register, after deleting stabilized ancilla factors. These rules follow by keeping even the measured qubits as part of the encoding, using fresh stabilizer workspace for resets. They also prove the claimed encoding by induction.
* With all outputs read, the map is a row. Each nonzero row as a linear map thus has effect $w_h|s\rangle\langle s|$ for a rank-one stabilizer projector on the inputs, with $w_h=2^{-\#\mathrm{fair}}$. Here fair counts only stripped fair steps, excluding independent logical queries even if their physical probabilities happen to be equal. The weight is common to all nonzero rows for a fixed $h$. After $h$ the final readout is fixed, and the types of its steps are independent of signs. In the fair step the two possible Clifford updates differ by a Pauli up to phase.
* Fixing a tape of independent stripped fair bits gives exactly the type of pruned tree of §2 after skipping forced operations. A finite complete readout has $t$ independent logical answers. Infinite paths that never reach such an output contribute no leaves. Averaging any count of the refined rows over this tape gives the sum of their weights $w_h$. This works also for countably many finite histories by nonnegativity. We use this argument separately at each cost.

Set $M_j=A_{hj}/\sqrt{Rw_h}$, suppressing $h$. Each nonzero entry in modulus squared is a leaf probability. We also need relative phases of different rows. With halves of $t$ Bell pairs fed to the symbolic input instead, the state at $h$ including the extra reference is, up to normalization, a pure stabilizer state. Measuring the final labels gives on the extra reference the transposes of the rows, with a common factor. Nonzero normalized rows are related by Paulis up to eighth-root phases with a common phase removed. Indeed stabilizer computational support is an affine binary space with equal moduli and relative fourth-root phases. The translation parts of the stabilizer act transitively on this support: diagonal stabilizers constrain it to an affine set whose dimension equals the rank of the translation parts. A translation between two labels therefore relates their slices by a signed Pauli with a fourth-root phase. These facts also follow by applying the stabilizer equations in the computational basis.

Consequently after removing a single global phase the entries of $M_j$ belong to $K$. Their pairwise products with complex conjugation on the second factor belong to $D^{-1}\mathbb Z[\zeta]$, where $D=(\sqrt2)^{3t}$. Indeed a cross dyad of normalized rows is a stabilizer projector times a Pauli up to a root of unity. The projector contributes $2^{-t}$ and each resource Pauli expectation belongs to $\{0,1,\pm1/\sqrt2\}$. The field involution $\bullet$ fixing $i$ and reversing $\sqrt2$ commutes with complex conjugation and sends $T$ to $ZT$ up to phase. It leaves stabilizer projectors invariant entrywise. Thus squared moduli of the conjugate entries are the corresponding leaf probabilities on $(ZT)^{\otimes t}$.

Call $h$ exceptional if any of its rows is high in (2) on either input. On the actual bank the history probability is
$$
 Rw_h\sum_{j=0,1}\|M_j B\|^2\le 2R^3 w_h F^t.
$$
Counting at least one row for each exceptional $h$, (2) and fair-tape averaging bound the probability of exceptional histories of cost $t$ by $4R^3 2^{-t/500}$. On every other history
$$
 \|M_j\|^2,\ \|M_j^\bullet\|^2\le \beta=R^2 2^{-at}. \tag{5}
$$
For all histories the same statement holds with $\beta=R^2$. Operator norms here are bounded by Frobenius norms. These bounds are uniform in the initial classical seed.

## 4. The field of an exactly returned bank

On a positive-probability history exact return implies $M_j B=\lambda_j B$. Both eigenvalues belong to $E_B$ by its definition. The normalized output population is $q=|\lambda_1|^2/(|\lambda_0|^2+|\lambda_1|^2)$. Suppose $\lambda_1\ne0$. Write $e=e_B$ and
$$
 b_* = |N_{E_B/K}\lambda_1|^2 \in\mathbb Q(\sqrt2).
$$
This is the product of $|\lambda_{1,l}|^2$ over $e$ embeddings fixing $K$, including the given one. Every image is an eigenvalue of $M_1$, so $b_*\le|\lambda_1|^2\beta^{e-1}$. Each squared modulus is an eigenvalue of $M_1\otimes\overline{M_1}$, and after multiplication by $D$ is an algebraic integer by §3. Hence $D^e b_*$ is an algebraic integer in the real quadratic field.

To bound $b_*^\bullet$, extend $\bullet$ to the algebraic closure. In the product defining $b_*$, images of the first factors are eigenvalues of $M_1^\bullet$ and images of their complex conjugates are eigenvalues of $\overline{M_1^\bullet}$, since the two maps commute on $K$. Their products have modulus at most $\beta$. Commutation on the whole algebraic closure, and algebraicity of the bank vector, are unnecessary. Taking the nonzero quadratic norm gives
$$
 1\le D^{2e}|b_* b_*^\bullet|
 \le D^{2e}|\lambda_1|^2\beta^{2e-1}.
$$
It follows from (5) that on a nonexceptional history
$$
 q=0\qquad\text{or}\qquad q\ge \tfrac12 R^{-4e}\,2^{-e(3-2a)t}. \tag{6}
$$
With $a=0$ this bound applies everywhere.

## 5. From population to expected cost

Take $\theta=2\arcsin(\sqrt\epsilon\,L)$ for sufficiently small $\epsilon$, and $k=\lfloor (L-4\log_2 L)/(e(3-2a))\rfloor$. For $t\le k$ the bound (6) forces $q=0$ or $q\ge4\epsilon L^2$ for all sufficiently large $L$, except possibly on exceptional histories of cost $t>\sqrt L$. Indeed up to $\sqrt L$ the universal version with $a=0$ suffices. The total probability of the possible exceptions is at most $4R^3\sum_{t>\sqrt L} 2^{-t/500}=o(1)$.

For a pure branch with either allowed population the infidelity to the target is at least $\epsilon L^2$. Aligning phases can only increase fidelity, and the difference in population angles $\arcsin\sqrt q$ from the target angle $\arcsin(\sqrt\epsilon L)$ is at least the latter angle (use $\sin(2x)\le2\sin x$ at small $x$). By the unconditional full diamond bound, testing the target projector gives mean infidelity at most $\epsilon/2$. Thus $\Pr(t\le k)\le 1/(2L^2)+o(1)$, also after averaging classical randomness.

Expected cost on this input alone is at least $(k+1)(1-o(1))$. The estimates are uniform over eligible protocols for this angle, including protocols of infinite expected cost. Taking the infimum, then the worst angle and the lower limit proves (1) and its bank version. This proof concerns the single-qubit quantity in the displayed definition. It does not determine a many-qubit joint limit.
