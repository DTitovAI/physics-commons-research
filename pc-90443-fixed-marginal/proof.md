# Exact extensions and vanishing-error simulation of bipartite channels

Denis Titov · Independent researcher · PC-90443

## 1. Results and conventions

Use the symmetric classical swap and the bilateral non-signalling (NS) superchannels in [Zhu, Zhao and Wang (ZZW), v2](https://arxiv.org/abs/2408.02506v2). All dimensions are finite. Costs are base-two bits **per direction**. A capital letter may denote a channel or its unnormalized Choi matrix in fixed bases. Write $J$ for the target, $H=I_{A_0B_0}$, $J_A=\operatorname{Tr}_{B_1}J$, $J_B=\operatorname{Tr}_{A_1}J$. A positive Choi matrix has mass $a$ if its output trace is $aH$. An NS marginal at B has the form $I_{A_0}\otimes Y_{B_0B_1}$, and similarly at A. All tensor products below place named factors in canonical order. In particular adjoining a state to a marginal adds just the missing output.

Define four **masses**, without logs or rounding.

* $g_B(J)$ is the least $a$ for which $V\ge J$, $V_A=aJ_A$ and $V_B$ is NS.
* $h_B(J)$ is the least $a$ for which $Y_B\ge J_B$ is an NS marginal of mass $a$.
* $g_A,h_A$ exchange A and B. In particular $g_A$ fixes the B output.

They are SDPs. They lie in $[1,\infty)$ and attain their optima. For example, summing the conjugates of $J$ under a unitary error basis on B, including the identity, gives $d_{B_1}^2 J_A\otimes\pi_{B_1}$ feasible for $g_B$. The trace bounds give compact sublevel sets. Equivalently, $\log g_B$ minimizes channel max-relative entropy to a channel non-signalling towards B with the **same A marginal as the target**.

For arbitrary $J$ the following hold, writing $J^n=J^{\otimes n}$, $D_*=\mathfrak D_{\max}^{\leftrightarrow}$, $D=\mathfrak D^{\leftrightarrow}$ and suppressing the bidirectional subscript on costs.

$$
 S_0(J)=\max_{i=A,B}\inf_{n\ge1}\frac{\log g_i(J^n)}n,\qquad
 D_*^\infty(J)=\max_{i=A,B}\log h_i(J). \tag{1}
$$

The two rates in (1) can differ even with signalling both ways. $D_*$ fails additivity. In the first formula the one-use masses can overestimate the rate even without integer rounding. In the second formula the $h_i$ are the exponentials of ZZW's negative conditional min-entropies.

$$
 S(J)=\lim_{\epsilon\downarrow0}\limsup_n\frac{D_*^\epsilon(J^n)}n
     =\lim_n\frac{D(J^n)}n. \tag{2}
$$

In fact the cost rate at **every fixed** $0<\epsilon<1$ is the last limit, with exponentially vanishing simulation error achievable above it. The last equality and these stronger properties invoke [Gao, Ji and Liu (GJL), v1](https://arxiv.org/abs/2609.30762v1), Theorems 2, 3 and 11. The first equality needs no channel equipartition theorem. $D(J)$ itself can strictly overestimate $S(J)$. An unrelated single-letter characterization of either cost remains open here.

## 2. Two completions

Use ZZW Theorem 10, Eq. (86). Before rounding, its minimum $m=M(J)$ is given by $V,W,X\ge J$, $X$ NS on both sides, and
$$
 V_A=mJ_A,\quad W_B=mJ_B,\quad X_A=W_A,\quad X_B=V_B. \tag{3}
$$
The exact operational cost is $\log\lceil M\rceil$. Write $T(J)=2^{D_*(J)}$, the minimum mass of an NS $X\ge J$ with no extension constraints.

Given feasible $V,W$ for $g_B,g_A$ of masses $a,b$ respectively, put $P_B=V_B-J_B$ and $P_A=W_A-J_A$. These positive residuals have output traces $(a-1)H$ and $(b-1)H$. Choose any fixed output states $\tau_A,\tau_B$. Set
$$
\begin{aligned}
 X &= J+\tau_A\otimes P_B+P_A\otimes\tau_B,\\
 V'&= V+(b-1)J_A\otimes\tau_B,\\
 W'&= W+(a-1)\tau_A\otimes J_B .
\end{aligned}
$$
Indeed $X_B=V_B+(b-1)H\otimes\tau_B=V'_B$ and $X_A=W_A+(a-1)H\otimes\tau_A=W'_A$. Both are NS. Also $V'_A=(a+b-1)J_A$ and $W'_B=(a+b-1)J_B$. This proves the upper bound below. Reading (3) gives the lower bound.
$$
 \max(g_A,g_B)\le M\le g_A+g_B-1. \tag{4}
$$
For $T$ the same formula for $X$ works directly with $P_i=Y_i-J_i$ from the two $h_i$ optimizations. Conversely, tracing $X$ supplies both $Y_i$. Thus
$$
 \max(h_A,h_B)\le T\le h_A+h_B-1. \tag{5}
$$

Products of feasible extensions are feasible for the same direction on the product. Hence each $\log g_i(J^n)$ is subadditive. Fekete's lemma and (4) give the first limit in (1), since $\lceil M\rceil\le 2\max_i g_i$. In (5) each $h_i$ is multiplicative by ZZW Definition 12 and Lemma 13. For completeness, minimize $a$ subject to $I_{A_0}\otimes Y\ge J_B$ and $\operatorname{Tr}_{B_1}Y=a I_{B_0}$. Its dual maximizes $\langle L,J_B\rangle$ over $L\ge0$, $\operatorname{Tr}_{A_0}L=Z\otimes I_{B_1}$, $\operatorname{Tr}Z=1$. These constraints follow by pairing the first inequality with $L$ and the trace equation with $Z$. A large positive scalar identity is strictly primal feasible. Tensor primal and dual certificates in the same direction to obtain equality. This proves the second part of (1).

## 3. An input-independent smoothing construction

For channels use distance $\frac12\|\cdot\|_\diamond$. If $Q$ is a channel within $\epsilon$ of $J$ and $tE\ge Q$ for an NS channel $E$ and $t\ge1$, choose $0<\eta<1$ and put
$$
 L=(1-\eta)Q+\eta E,\qquad m=t/\eta.
$$
Then $tE\ge L$ and $mL_i\ge tE_i$ on both sides. In (3) with target $L$ use
$$
\begin{aligned}
 X &=tE+(m-t)H\otimes\tau_A\otimes\tau_B,\\
 V &=tE+(mL_A-tE_A)\otimes\tau_B,\\
 W &=tE+\tau_A\otimes(mL_B-tE_B).
\end{aligned}
$$
Every added term is positive. The residual marginal traces are $(m-t)H$, giving both cross equalities. This simulates $L$ exactly with alphabet $\lceil m\rceil$, at distance at most $\epsilon+\eta$ from $J$. Conversely any simulation output obeys (3) with its available alphabet, or use ZZW Theorem 7. Therefore
$$
 D_*^\delta(J)\le S^{(1)}_\delta(J),\qquad
 S^{(1)}_{\epsilon+\eta}(J)\le D_*^\epsilon(J)+\log(1/\eta)+1. \tag{6}
$$
Take $\epsilon=\eta=\delta/2$ on the right. Apply to entire blocks, divide by block length, take limsup and then let $\delta$ decrease to zero. This proves the first equality of (2). No setting $\eta=0$ is justified.

For GJL take the input and output of a single use to be the joint input and output, and the alternatives at length $n$ to be all NS channels across $A^n:B^n$. F1 holds by closed linear constraints and positivity within the compact channel set, with the depolarizing replacer as a member. F2 holds by multiplying the two marginal identities. The same full-rank replacer gives F3. Arbitrary correlations across uses are allowed. Their $E_n$ is exactly $D(J^n)$, including the reference optimization inside the infimum, and their $Z_n^{2\epsilon}$ is $D_*^\epsilon(J^n)$ because they use the full diamond norm. Their Theorems 2 and 11 give a common ordinary limit per use for these two quantities at fixed $0<\epsilon<1$. Equation (6) sandwiches the operational rate at the same limit. For a rate strictly above it choose an intermediate rate $s$. GJL Theorem 3 gives exponentially accurate channels $Q_n\le 2^{ns} E_n'$ with $E_n'$ NS. Choose $\eta=2^{-n\kappa}$ with $s+\kappa$ still below the desired rate. The construction gives exponential accuracy with the claimed rate. Below the limit the error must tend to one, by the fixed-error conclusion.

## 4. A strict asymptotic gap with signalling both ways

First let only Alice have input dimension $d\ge2$ and give Bob the output of the depolarizing channel
$$
 C_p(Z)=pZ+(1-p)\operatorname{Tr}(Z)I/d,\quad 0<p<1.
$$
Give Alice **all** of its Stinespring environment, retaining the joint isometry $U$. Explicitly use the Kraus list $\sqrt p I,\sqrt{(1-p)/d}|j\rangle\langle k|$ with orthogonal labels at Alice. Call this channel $J$. Since $B_0$ is trivial, $h_A=1$. The least replacer mass dominating $C_p$ is $h_B=1+(d^2-1)p$. The uniform replacer attains it by inspection of $p|\Omega\rangle\langle\Omega|+(1-p)I/d$ with $\Omega=\sum_j|jj\rangle$, and testing on $\Omega/\sqrt d$ forces this mass for any replacer.

We show $g_B(J^n)=d^{2n}$. Write $D_0=d^n$. The dilation $U^{\otimes n}$ of Alice's marginal is minimal because its complementary output on the maximally mixed input has full rank $D_0$. Equivalently the $D_0$ Kraus operators for Alice indexed by Bob are linearly independent. Any positive $V-J^n$ with A marginal $(a-1)J_A^n$, when $a>1$, is $(a-1)$ times a postprocessing on Bob of $J^n$. Indeed its normalized Choi extension is obtained by a channel on a purifying system of the fixed marginal. To see this, purify the extension, match Schmidt vectors across the marginal versus the purifying space by an isometry, and trace the extra system. Normalization here divides the residual by $a-1$ and Choi vectors by the square root of input dimension. Thus $V$ acts on Bob through $F=\mathrm{id}+(a-1)G$ for a channel $G$. The case $a=1$ has zero residual.

If $V_B$ is NS then $F C_p^{\otimes n}$ is a scaled replacer. Since $C_p$ is invertible on the matrix space and trace preserving, its linear inverse preserves trace too. Thus $F(Z)=\operatorname{Tr}(Z)Y$ with $\operatorname{Tr}Y=a$. The CP inequality $F\ge_{\rm CP}\mathrm{id}$ forces $a\ge D_0^2$ by the same normalized entangled-vector test. Uniform twirling on Bob attains equality. In this one-input case $g_A=1$.

Now tensor the channel at $d=2,p=1/9$ with a dephased noiseless bit from Bob to a separate register of Alice. For this reverse bit alone $g_A=h_A=2$ (fill the other output letter), $g_B=h_B=1$. Tensoring directional witnesses and (1) give $S_0\le2$. Fixing the reverse input and discarding the extra A output in any B-extension recovers the previous lower bound at each power, so $S_0=2$. Similarly $h_A=2$ and $h_B=4/3$ by tensor multiplication, hence $D_*^\infty=1$. The two directional signals are nonconstant. This also strictly separates $S_0$ from ZZW's conditional-min-entropy bound.

## 5. Additivity and two different failures of one-use substitution

**Opposite noiseless letters.** Let the factors be a dephased noiseless $k$-letter channel in each of the two opposite directions, with unused ports trivial. Each has $T=k$ by marginal domination and the uniform replacer. Their product has $T=k$ too. Its lower bound comes from either marginal. For the upper bound add the same uniform cyclic shift to both transmitted letters. The resulting channel is NS and contains the desired channel with weight $1/k$. Thus $D_*$ fails tensor-product additivity for $k>1$. This argument just uses the classical swap benchmark of ZZW.

**Identical copies for exact cost.** Take a binary input $x$ at A. With $B_0$ trivial we have $M=g_B$ by (4). The target is $J$ from the isometry
$$
 |x\rangle\longmapsto (|x,x\rangle_A|x\rangle_B+|x,*\rangle_A|*\rangle_B)/\sqrt{2},
$$
**followed by dephasing B only**. Its A marginal has the displayed isometry as a minimal dilation since the complementary output on the maximally mixed input is diagonal and all three B symbols occur. Alice retains coherence between the two erasure branches. Dephasing her would change the fixed-marginal constraint. Its complementary channel from this dilation is classical erasure, and its extension to the target uses dephasing $\Delta$ on B. The purification argument of Section 4 now gives $F=\Delta+(a-1)G$ on the three-symbol environment, also at any block length with $\Delta^{\otimes n}$. On diagonal inputs followed by output dephasing, this means a nonnegative row matrix $K$ of common row sum $a$, with diagonal entries at least one. Conversely any such $K$ is realized by measuring the environment in that basis and using its entries as weights. The residual $K-I$ is CP in this classical realization. The composed observation must have an input-independent distribution.

For one use the two rows for symbols 0 and 1 must coincide since the erasure row cancels. Thus $a\ge2$, attained by filling both bit rows with one of each bit and the erasure row with two erasures. For two uses take $a=3$ and the following row rules.

* For two observed bits give weight one to the pair, half to each of the two single-bit flips, and one to the empty observation $**$.
* For one observed bit give weight one to the original record, one to the flipped bit in the same position, and half to each complete pair with the opposite bit at that position.
* For no observed bits give weight three to $**$.

For every input the four equiprobable mask rows sum to one at each complete pair, one at each singleton record and four at $**$. They total 12 and give identical output laws after division by four. Consequently $S_0\le(\log 3)/2<\log 2=\log g_B(J)$. This is a continuous-mass gap before rounding.

**Relative entropy for a flagged direction.** On classical bit inputs $x,y$, choose with equal probabilities the outputs $(y,*)$ and $(*,x)$ in A,B order. Dephase both inputs. Then
$$
 D(J)=\log(3/2),\qquad S(J)=\lim_n D(J^n)/n=1/2 .
$$
Test a competing NS channel on uniform inputs retained as a classical reference and read both output symbols. Write $u,v$ for the probabilities of the two respective correct records under that competitor, averaged over the inputs. Write $a,b$ for the two probabilities of non-erasure on A and B. NS gives $u\le a/2,v\le b/2$ since each active marginal has to guess a remote fair bit. Also $u\le 1-b,v\le 1-a$. Hence $u+v\le2/3$, and the binary test for any correct record gives the lower bound on $D$. The channel giving equal thirds to the two correct records and $(1-y,1-x)$ is NS and dominates $J$ with mass $3/2$. This proves the upper bound by $D\le D_*$.

For a block use the same uniform-input test and retain just the information about $x^n$ and Bob's output. Any NS competitor gives independent variables, so relative entropy is at least their target mutual information $n/2$, the mean number of unerased bits. Conversely condition on a mask of $k$ transmissions to A. Pad the two transmitted strings to length $\ell=\max(k,n-k)$ and XOR them with the same uniform $\ell$-bit string, then undo the padding and insert erasures. Each marginal is uniform on active coordinates independently of remote inputs. The target record has conditional probability at least $2^{-\ell}$ in this NS comparison. Mix with the correct independent mask law. For any input with a reference, retain the dephased input labels and mask in an auxiliary classical register common to the two output constructions. Conditioned on these labels the reference states are identical and the classical output divergence is at most $\ell$. Discarding the register cannot increase it. Therefore $D(J^n)\le\mathbb E\ell\le n/2+\sqrt n/2$. This proves the limit and the strict gap.

These examples concern specified one-use expressions. Neither nonadditivity on different factors nor a gap for one expression precludes all possible single-letter formulas.
