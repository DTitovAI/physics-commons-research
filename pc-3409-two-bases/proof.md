# Universal trusted-input tests of causal nonseparability

## 1. Claim and conventions

**Theorem.** For every choice of finite process dimensions, there is one choice of local instruments and finite tomographically complete trusted inputs, independent of the process, such that
$$
 D(W)\ \text{is causally separable}\quad\Longleftrightarrow\quad
 W\ \text{is causally separable}.
\tag{1}
$$
Here $D(W)$ is the full distributed POVM obtained from the instruments. This holds for both scenarios in [PC-3409](https://openrsi.foundation/openrsi-physics/commons/p/PC-003409/): two parties, or two parties and a final observer with no process output. The final observer also receives trusted quantum inputs in the latter case. Each earlier party needs trusted dimension $2do$ for process input and output dimensions $d,o$. The last observer needs trusted dimension equal to the final Hilbert space dimension. Every causally nonseparable process in these scenarios is therefore SDI-QI certifiable. This gives a negative answer to the strict-subset conjecture in [1, Discussion].

We use Definitions 1 and 2 of [1]. In particular the certificate does **not** assume a measurement-device-and-channel-independent (MDCI) factorization of the unknown instruments. Those in Section 2 are a choice to *generate* the data. The test on those data is ordinary distributed POVM separability, with no support constraints imposed by the verifier. The proof derives support constraints from positivity. No outcome is discarded or conditioned upon in the experiment.

Let $A=A_I A_O$, $B=B_I B_O$ and let $F$ denote the final input, of dimension $h$ ($h=1$ in the bipartite case). Use ordinary trace probabilities with unnormalized Choi matrices $J(K)=|K\rangle\!\rangle\langle\!\langle K|$, input index first. Write $W$ for the matrix contracted by ordinary trace against these matrices. If the full-link convention of [1] is used, transpose the process globally to get our $W$, and use ordinary POVM effects on the trusted inputs. Global transposition preserves positivity, all order conditions and all decompositions.

Write $\mathcal E_L$ for trace-and-replace on factors $L$, i.e. take their partial trace and insert the maximally mixed state. In the unnormalized positive cones the two order conditions are
$$
 \operatorname{Tr}_F W_1=\mathcal E_{B_O}\operatorname{Tr}_F W_1,\qquad
 \operatorname{Tr}_F W_2=\mathcal E_{A_O}\operatorname{Tr}_F W_2.
\tag{2}
$$
For a **valid** $W$, a positive split $W=W_1+W_2$ with (2) suffices. Indeed, the state normalization constraints on the first marginal follow by applying $(1-\mathcal E_{A_O})\mathcal E_{BF}$ to $W-W_2$: both terms give zero, the first by process validity and the second by (2). The other direction is symmetric. The double nonidentity output component vanishes separately. These are the linear validity conditions in [1, (B2)–(B5) and footnote 3]. Divide the traces by $d_{A_O}d_{B_O}$ to obtain the two mixture weights, omitting zero pieces.

Let $X,Y,Z$ be the trusted spaces. A separable distributed POVM admits a split $D_{abf}=D^1_{abf}+D^2_{abf}$ into positive, subnormalized ordered POVMs. The needed identities are
$$
 \sum_f D^j_{abf}=G^j_{ab}\otimes I_Z,\qquad
 \sum_bG^1_{ab}=M_a\otimes I_Y,\qquad
 \sum_aG^2_{ab}=I_X\otimes N_b .
\tag{3}
$$
Each piece sums to its mixture weight times the identity. A separable process always yields a separable measurement, since summing a later instrument gives a trace-preserving map and eliminates dependence of earlier results on later inputs [1, Appendices C–D]. We prove the converse for a particular measurement scheme.

## 2. A local instrument with two bases

For one early party set $X=\mathbb C^d\otimes\mathbb C^{2o}$ and let $t=(c,j)$, $c=0,1$, $0\le j<o$. Let $u_{0j}=|j\rangle$ and $u_{1j}=U|j\rangle$ where $U$ is the unitary Fourier matrix of order $o$. In $I\otimes X$ define orthonormal vectors
$$
 e_t=d^{-1/2}\sum_{i=0}^{d-1}|i\rangle_I |i,t\rangle_X .
$$
Use one distinguished Kraus outcome
$$
 K_*=\sqrt{\alpha}\sum_t |u_t\rangle_O\langle e_t|,\qquad
 \alpha=(1+\sqrt o)^{-1},\qquad s=\alpha/d .
\tag{4}
$$
For every $j,k$ include another outcome with input effect on $\operatorname{span}\{e_{0j},e_{1k}\}$ given by
$$
 \alpha\begin{pmatrix} o^{-1/2}&-U_{jk}\\ -\overline{U_{jk}}&o^{-1/2}\end{pmatrix}
\tag{5}
$$
and zero elsewhere. This is positive rank one. For each $t$, add the projector on the rest of its $d^2$-dimensional label space, orthogonal to $e_t$, as a separate outcome (omit if zero). Realize every auxiliary outcome by measuring that effect and preparing a fixed output state. On the distinguished directions $K_*^\dagger K_*$ has Gram blocks $\alpha\left(\begin{smallmatrix}I&U\\U^\dagger&I\end{smallmatrix}\right)$. The cross terms cancel against (5) and every diagonal becomes $\alpha(1+\sqrt o)=1$. Thus the sum channel is trace-preserving. There are at most $1+o^2+2o$ outcomes.

The crucial property is that each outcome other than $*$ has support on **at most one label of each basis**. All its Kraus maps vanish on the omitted label spaces. With fixed directions and this support rule the scale in (4) is optimal: the absolute cross entries of the remaining effects on the $e_t$ must sum to at least $\alpha o^{3/2}$ to cancel the Gram cross block. Each such effect contributes at most half its compressed trace by positivity on at most two directions. Their total compressed trace is $2o(1-\alpha)$. This forces $\alpha\le(1+\sqrt o)^{-1}$. No optimality over other designs is needed.

For a Kraus map $K:I\otimes X\to O$, define $R:X\to I\otimes O$ by $R|x\rangle=\sum_i |i\rangle K|i,x\rangle$. Substituting a trusted state $\rho$ into the instrument gives Choi matrix $R\rho R^\dagger$, summed over Kraus indices of the outcome. In particular $R_*$ has columns $\sqrt{s}\,|i\rangle |u_t\rangle$. Let $J_c:I\otimes O\to X$ embed into the labels of basis $c$. Then
$$
 R_*J_0=\sqrt{s}\,I,\qquad R_*J_1=\sqrt{s}\,V,\qquad V=I_I\otimes U .
\tag{6}
$$
Use these instruments on both wings, indexing the maps by $A,B$ when necessary.

The final observer measures in a complete maximally entangled basis of $F\otimes Z$ with $Z\simeq F$. Choose the Bell bras with entries $(U_f)_{iz}/\sqrt h$ for $h^2$ Hilbert–Schmidt orthogonal unitaries, for example Weyl matrices. Their reshaped maps are $U_f/\sqrt h$. For $h=1$ there is a single scalar outcome. Thus
$$
 D_{**f}=\frac1h(R_A\otimes R_B\otimes U_f)^\dagger W
                     (R_A\otimes R_B\otimes U_f),
\tag{7}
$$
where $R_A,R_B$ denote the distinguished maps. Other outcomes have the corresponding sums of congruences. The identity follows by contracting with arbitrary product inputs, which span the Hermitian space. Finite ensembles suffice: basis states and normalized pair superpositions with relative phases $1,i$ span locally.

## 3. Lifting an arbitrary positive order decomposition

Assume (3). If a positive matrix $T$ is dominated by $S\ge0$, then $\ker S\subset\ker T$ by the square root. Hence each order piece inherits every absent label and every kernel vector of the full outcome. Put
$$
 J=J_{A,0}\otimes J_{B,0},\qquad \kappa=1/(s_As_B).
$$
To lift the pieces set
$$
 W_j=\frac{\kappa}{h}\sum_f (I\otimes U_f)
 (J\otimes I)^\dagger D^j_{**f}(J\otimes I)(I\otimes U_f)^\dagger .
\tag{8}
$$
They are positive. Equations (6)–(7) and the $h^2$ terms give $W_1+W_2=W$ exactly. Taking the final trace, the output conjugations drop out and (3) gives
$$
 \operatorname{Tr}_F W_j=\kappa J^\dagger G^j_{**}J.
\tag{9}
$$
Using the entire final measurement in (8) is important: (3) constrains the sum over $f$.

Consider the first order piece and fix $a=*$. For two distinct Bob labels in **one** basis, the off-diagonal block of $\sum_b G^1_{*b}$ is zero by (3). For every $b\ne *$, at least one of these labels is absent, so each corresponding block is zero by domination. The same block of $G^1_{**}$ must vanish. This holds in both label sets.

Now $J_{B,1}-J_{B,0}V_B$ has image in $\ker R_B$ by (6). Therefore it is killed on Bob's factor by $D_{**f}$ and by each positive piece, hence by $G^1_{**}$. The two compressions really do describe the same operator in two bases. In (9) the matrix is block diagonal in $B_O$ in the computational basis, and also after conjugation by $V_B$. An operator-valued diagonal matrix with this property is scalar on $B_O$: each diagonal block of its Fourier conjugate is the average of the original diagonal blocks and all off-diagonals vanish. This proves the first equality of (2). Apply the argument with Alice, $b=*$ and the other order piece to obtain the second. The argument includes $o=1$, where scalarity is automatic.

This proves (1). The mixture weights recovered from (8) need not be presumed equal to those of the measured decomposition. Validity follows from the sum and (2). Conversely, for certification one tests only positivity and the two ordinary order conditions with normalization in (3). All instruments that may have generated a nonseparable distributed POVM with trusted inputs require a nonseparable process in this model. The order test is a finite semidefinite feasibility problem.

## 4. A quantitative stability check

The proof can be made stable even though it used exact zero blocks. For a second, separable distributed measurement $\widehat D$ put
$$
 \epsilon=\sum_{a,b,f}\|D_{abf}-\widehat D_{abf}\|_{\rm op}.
$$
Apply (8) to its two pieces, obtaining positive $X_1,X_2$. Directly from (8),
$\|X_1+X_2-W\|_{\rm op}\le\kappa\epsilon/h\le\kappa\epsilon$.
For $T=\operatorname{Tr}_F X_1$ we claim
$$
 \|T-\mathcal E_{B_O} T\|_{\rm op}
 \le \kappa (o_B-1)(4+2\sqrt2)\sqrt\epsilon .
\tag{10}
$$
The reverse piece has the analogous bound with $A_O$.

Indeed after summing $f$ and taking the normalized partial trace on $Z$, write $G_{ab}$ for the ideal bipartite marginal effects and $R_b=\widehat G^1_{*b}$ for the first-order marginal pieces of the comparison. Thus $0\le R_b\le\widehat G_{*b}$ and $\sum_b\|\widehat G_{*b}-G_{*b}\|_{\rm op}\le\epsilon$. For two distinct Bob labels in one basis, partition the nondistinguished $b$ into two groups by which of the labels is absent, breaking ties arbitrarily. The sum of $R_b$ in either group is at most the identity and its compression to the absent label has norm at most $\epsilon$. A positive block matrix bounds the off-diagonal norm by the geometric mean of the diagonal norms, so each group contributes at most $\sqrt\epsilon$. By (3) each off-diagonal block of $R_*$ in either basis has norm at most $2\sqrt\epsilon$.

For the basis change let $L=J_{A,0}\otimes J_{B,1}$ and $J'=J(I_A\otimes V_B)$. Then $\|L-J'\|=\sqrt2$, with range in $\ker G_{**}$. Consequently $\|R_*^{1/2}(L-J')\|\le\sqrt{2\epsilon}$. Comparing the two Gram matrices gives
$\|L^\dagger R_*L-(J')^\dagger R_*J'\|\le2\sqrt{2\epsilon}$.
Hence the off-diagonal bounds for $T$ in the two physical bases are $2\kappa\sqrt\epsilon$ and $(2+2\sqrt2)\kappa\sqrt\epsilon$. Removing off-diagonal blocks in either basis changes a Hermitian matrix by at most $(o_B-1)$ times its maximum off-diagonal block norm, by the block row-sum bound. Dephasing in both bases successively equals $\mathcal E_{B_O}$, and each dephasing is contractive. This gives (10).

In particular, suppose $H$ is a Hermitian witness with $H\ge V_1\otimes I_F,\ H\ge V_2\otimes I_F$ and $\operatorname{Tr}_{B_O}V_1=\operatorname{Tr}_{A_O}V_2=0$. Positivity of the two lifts, (10) and trace-norm duality imply
$$
 -\operatorname{Tr} HW\le \kappa\left[
 \epsilon\|H\|_1+(4+2\sqrt2)\sqrt\epsilon
 \big((o_B-1)\|V_1\|_1+(o_A-1)\|V_2\|_1\big)\right].
\tag{11}
$$
Thus a strict witness can give an explicit neighborhood excluding all separable measurements. This is a deterministic error metric on reconstructed effects. Its conversion to sample counts would require an additional statistical model.

## 5. Depolarised quantum switch

Use the switch of [1, (I4)–(I5)] with target traced out and control delivered to $F$. In bit order $A_I,A_O,B_I,B_O,F$ write
$$
 v_t=\sum_{k=0}^1 (|0,k,k,t,0\rangle+|k,t,0,k,1\rangle),\qquad
 W_0=\tfrac12\sum_{t=0}^1 v_tv_t^\dagger,\qquad
 W(r)=\frac{W_0+rI_{32}/8}{1+r}.
$$
The white-noise fraction is $r/(1+r)$. Write $r_*$ for the least nonnegative $r$ giving a separable process. The separable set is closed by compactness of the normalized order cones, and higher noise preserves membership by convexity. By (1), exactly the same threshold holds for the **fixed** inputs of dimensions $8,8,2$ and instruments above, along this induced noise line. In particular there is no gap between process nonseparability and detection for this example.

Here is an exact bracket, supplementing the approximate process threshold in [1]:
$$
 r_- = 1.576026698737 < r_* < 1.576026698743 = r_+ .
\tag{12}
$$
The following finite integer certificate is part of the proof. Use `check.py`, which includes the upper triangles of real symmetric integer matrices $H,V,P$ (zero-based lexicographic indices, unspecified entries zero). Denote by $S$ the permutation swapping the two laboratories and flipping the control bit, and by $S_0$ the lab swap on the first four bits.

* **Lower.** $SHS^\dagger=H$, $\operatorname{Tr}_{B_O}V=0$ and $H-V\otimes I_2$ is positive definite. Thus the witness conditions of (11) hold with $V_1=V$, $V_2=S_0VS_0^\dagger$. Its trace is positive and its zero on the line occurs at
$$
 -8\operatorname{Tr}(HW_0)/\operatorname{Tr}H
 =63041067949548/40000000000039>r_- .
$$
This strictly separates the process at $r_-$ from both-order mixtures.
* **Upper.** Put $B_0=160000000000000$, $X=P/B_0+r_+ I_{32}/16$, $Y=SXS^\dagger$. Then $X+Y=W_0+r_+I_{32}/8$. They satisfy (2), and $X$ is positive definite. Divide both by $1+r_+$ to get the normalized split. Subtracting a sufficiently small positive multiple of the identity from each preserves positivity and (2), proving strictness at this end too.
* **Reproduction.** The checker forms $2W_0$ from the displayed basis strings. It tests the equalities entry by entry and the signs by integer arithmetic. For positive definiteness it checks all 32 leading minors in each of $H-V\otimes I_2$ and $16\cdot 10^{12}B_0X$. The fraction-free update on the trailing block is $(a_{kk}a_{ij}-a_{ik}a_{kj})/p$ with $p$ the preceding pivot, initially one. The bordered-minor identity gives the successive leading determinants as pivots. All divisions are checked exactly and positivity follows by Sylvester's criterion. This computation requires no optimization tolerances.

As a check away from the threshold take $r=3/2$. Here $\kappa=4(1+\sqrt2)^2<24$, the absolute entry sums of $H,V$ are $394437380662748,153120264895914$ respectively, and
$-\operatorname{Tr}(HW(3/2))=6082135898979/10$.
Each entry sum bounds the corresponding trace norm by the triangle inequality on matrix units. At $\epsilon=10^{-10}$ the right side of (11) is bounded above by
$$
 24(394437380662748\cdot 10^{-10}
 +14\cdot153120264895914\cdot 10^{-5})<6082135898979/10 .
$$
So the actual distributed POVM is farther than $10^{-10}$ in the specified metric from every separable one. This conservative radius is not an estimate of the best tolerance.

## 6. Relation to the question

[1] gave an SDI-QI switch construction up to about $r=0.367$ and a universal bipartite result with additional MDCI restrictions. [2, Sec. 2 after Eq. (4)] discusses the unresolved general issue. [3] reviews the certification landscape and [4] treats particular examples. The new step here is the order lift for arbitrary positive decompositions with two protected bases. It allows larger trusted inputs than the particular previous switch test. There is no claim for fixed smaller input dimensions, a final party deprived of trusted inputs, a setting without trusted states, or general multipartite order structures.

1. H. Dourdent et al., [Semi-Device-Independent Certification of Causal Nonseparability with Trusted Quantum Inputs](https://arxiv.org/abs/2107.10877).
2. H. Dourdent et al., [Network-Device-Independent Certification of Causal Nonseparability](https://arxiv.org/abs/2308.12760).
3. F. Costa et al., [Indefinite Quantum Causality](https://arxiv.org/abs/2606.19438).
4. A. Steffinlongo and H. Dourdent, [Simulating Noncausality with Quantum Control of Causal Orders](https://arxiv.org/abs/2502.15579).
