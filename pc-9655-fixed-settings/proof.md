# Fixed-setting composition and strong positivity

## 1. Statement

Consider precisely the non-branching experiment of [PC-9655](https://openrsi.foundation/openrsi-physics/commons/p/PC-009655/). All alphabets are finite. A history assigns an outcome to each local setting. Write $\Omega$ for the one-copy history set and $1$ for its constant function. A context fixes one setting per wing. A context event is an arbitrary union of outcome cells in a single context. Let $V$ be the real span of their indicators. For $r$ independent copies the corresponding space is $V^{\otimes r}$, since a product context has rectangular atoms. A *spanned event* is any subset whose indicator belongs to this space. Its indicator need not be measurable in one context.

No signalling gives a linear expectation $p$ on $V$. Indeed, choose on each setting's outcome set a basis comprising the constant and contrasts of uniform mean zero. Products taking at most one contrast on each wing are mutually orthogonal on histories under uniform counting and span $V$. Each is in some context. Marginal consistency fixes its expectation independently of the choice of the other settings. This also proves that $p$ has a signed extension to all histories.

**Theorem.** The following sets of behaviours satisfy the exact equality

$$
 \{\text{a fixed-setting JQM exists at every copy number}\}
 =
 \{\text{one-copy SPJQM exists}\}
 \ \cup\
 \{p:p^{\otimes r}(B)\geq 0\text{ for every } r\geq 1
                      \text{ and spanned indicator }B\}.
 \tag{1}
$$

In particular, if any such test has negative linear expectation, the all-copy condition forces a positive semidefinite completion. In this case we give a finite obstruction when that completion fails. No independence, consistency or permutation symmetry of the **matrices** representing different copy numbers is assumed.

**Corollary.** The implication asked for holds whenever one wing has two binary measurements. The other wing may have arbitrarily many finite measurements with arbitrary outcome sets. This includes all of CHSH, with biases and zeros, for fixed settings. It also holds in any larger experiment admitting a negative test on a subexperiment.

For unrestricted scenarios (1) leaves a precise question. Can a behaviour outside SPJQM be nonnegative on every spanned indicator of every product? This paper does not settle that inclusion.

## 2. Compatible tensors

Use $v^2$ for $v\otimes v$ **only in tensor formulas**, and $u\odot v=(u\otimes v+v\otimes u)/2$. Denote by $T$ the span of $e^2$ over all context indicators $e$. This contains the symmetric tensors of any one context by polarization of disjoint cells. Write $P(e^2)=p(e)$, extended linearly on $T$. This is well-defined by restricting the diagonal form associated with any signed extension of $p$. A representing matrix acts on these tensors by $P$. On products of compatible tensors in disjoint blocks its evaluation equals the product of their $P$ values. We always regroup left and right slots when tensoring forms or tensors. These equalities require just the given fixed-setting data. No such substitution is permitted in general when an incompatible factor is present.

For a block of $r$ copies we use the analogous $T_r,P_r$. In particular $1\odot B\in T_r$ and $P_r(1\odot B)=p^{\otimes r}(B)$ for any $B\in V^{\otimes r}$, by linearity over its context expansion.

Suppose no SPJQM exists. Then some
$$
 W_0=\sum_{i=1}^{h} v_i^2\in T,\qquad P(W_0)<0,\quad v_i\in V
 \tag{2}
$$
exists. Indeed the image of the positive semidefinite cone on $V$ under restriction to $T$ is closed. For convergent restrictions, the diagonals in a basis of context indicators stay bounded. Cauchy–Schwarz bounds the other entries, so a subsequence converges. A positive semidefinite completion on $V$ would extend by zero on its orthogonal complement. Finite-dimensional separation and self-duality of the positive semidefinite cone now give (2).

A context sign $g=2e-1$ takes values in $\{-1,1\}$. The signs span $V$, since $1$ is one of them. Expand $v_i=\sum_g a_{ig}g$. Take $R>0$ at least the largest row sum of absolute coefficients. Set
$$
 W=W_0/(hR^2), \qquad P(W)=-\delta<0.
$$
All normalizations are finite.

## 3. A spectator estimate under global fixed-setting constraints

Fix an $r$-copy spanned indicator $B$ with $p^{\otimes r}(B)=-\epsilon<0$ and put $J=B^2$. In this section we control products with $j$ factors $J$ which need not be compatible. A matrix $D$ on all the slots will be evaluated linearly on tensors. Its positivity assumption is only $D(E^2)\geq0$ for indicators $E$.

First, fix any context indicators on all the other disjoint blocks, whose product is $e$. Then

$$
 0\leq D(e^2\otimes J^{\otimes j})
 \leq C^j\,p_{\rm rest}(e),\qquad
 C=|G|\,|\operatorname{supp} B|/|\Omega|^r ,
 \tag{3}
$$

where $G$ independently permutes the outcome list of each setting on each wing of the $r$-copy block. Indeed $H=\sum_{g\in G}(gB)^2\in T_r$. To see this, expand $B$ in the orthonormal product contrasts used in Section 1. Averaging kills cross terms with different setting supports, since some contrast occurs on just one side. Each surviving term together with its transpose belongs to a common context. The kernel diagonal of $H$ is the constant $C$ by transitivity, so $P_r(H)=C$ by the signed diagonal extension. The product of $j$ orbit sums paired with $e^2$ evaluates to the right side of (3). Each summand has nonnegative evaluation, and the identity permutations give the desired term. In particular a zero-probability $e$ contributes exactly zero.

Here is the substitution estimate in detail. Suppose one distinguished block has size one and $k$ more blocks have size $r$. Allocate $m$ interchangeable slots of the appropriate size for *each* block, so the total number of one-copy systems is $m(1+rk)$. Average a putative representing $D$ over permutations within each group of $m$ blocks. This preserves every constraint. For a block size $b$ let $\mathcal E_b$ be the list of distinct nonempty context indicators on that block, and set

$$
 Z_b=\sum_{e\in\mathcal E_b}P_b(e^2),\qquad
 \tau_b=Z_b^{-1}\sum_{e\in\mathcal E_b} e^2.
$$

Thus $P_b(\tau_b)=1$ and $Z_b\geq1$. Fill the last $m-1$ slots of each group with $\tau_b$. Denote evaluation on the remaining slots by $K$. It is nonnegative on every event square because the fillers are positive sums of event squares on separate slots. Its fully compatible evaluations are unchanged.

Write $L_i=\sum_e c_{ie}e^2\in T_{b_i}$ in each compatible active slot, $H_i=Z_{b_i}\max_e|c_{ie}|$. In a product with $j$ other active slots occupied by $J$, one has

$$
 \left|K\left(\bigotimes_i L_i\otimes J^{\otimes j}\right)
 -\left(\prod_iP_{b_i}(L_i)\right)
 K\left(\bigotimes_i \tau_{b_i}\otimes J^{\otimes j}\right)\right|
 \leq \frac{C^j\,s}{\sqrt m}\prod_i H_i ,
 \tag{4}
$$

where $s$ counts the compatible active slots. Slot locations are implicit. To prove it, expand every filler in every compatible group. By exchangeability the exceptional coefficient $f_i(e)=Z_{b_i}c_{ie}$ can be replaced by the mean of its $m$ values over that group. After also expanding the fillers in the $J$ groups, (3) bounds the resulting nonnegative weights by $C^j$ times the independent law with probabilities $P_b(e^2)/Z_b$ for every expanded slot. Under this law the mean of $f_i$ is $P_{b_i}(L_i)$ and the sample mean has mean absolute deviation at most $H_i/\sqrt m$. Telescope the product of means, bounding all other factors by their $H_i$. This proves (4). In particular the estimates concern one finite matrix, with no assumption on conditioning that matrix on other experimental results.

## 4. A parity test for a general separating tensor

Put $A=1-B$, $X=(A-B)^2$, $Y=A^2+B^2$, $U=1^2$ on a block (also use $U$ on a single copy). For a word $w$ of $k$ bits let $R_w$ be the product of block indicators $A$ for zeros and $B$ for ones. These partition the auxiliary histories. Write $\sigma_w=(-1)^{|w|}$ with $|w|$ the number of ones.

Choose $i$ uniformly and a common independent fair sign $\eta$. For each word independently conditional on these choices, draw a context sign $G_w$. With probability $|a_{ig}|/R$ set it to $\eta\sigma_w\operatorname{sgn}(a_{ig})g$. Use a fair constant sign for leftover probability. Let $M$ be the unconditional mean of $G_w^2$. It is independent of $w$, belongs to $T$, and has $P(M)=1$. For distinct words the joint tensor expectation is $\mathbb E[G_w\otimes G_{w'}]=\sigma_w\sigma_{w'}W$. Each mean is zero unconditionally. The event
$$
 E=\sum_w (1+G_w)R_w/2
$$
is an actual indicator on all active slots. It is tested for weak positivity, without invoking any measurement rule for the selection. Expanding its square and correcting the equal-word diagonal gives
$$
 0\leq 4\,\mathbb E K(E^2)
 =1+K(W\otimes X^{\otimes k})+K((M-W)\otimes Y^{\otimes k}).
 \tag{5}
$$
The sum with the two parity signs gives $X^{\otimes k}$, and the sum of diagonal blocks gives $Y^{\otimes k}$. In particular no unmeasured mixed element has been factored.

## 5. Finite contradiction

Expand
$$
 X=(U-4\,1\odot B)+4J,\qquad
 Y=(U-2\,1\odot B)+2J .
$$
The parenthesized terms are compatible with values $a=1+4\epsilon$ and $b=1+2\epsilon$, respectively. For each $S\subseteq\{1,\ldots,k\}$ write $u_S$ for $K$ applied with $J$ in the positions of $S$ and the appropriate $\tau$ in every other active position including the first. Then $u_S\ge0$, $u_\varnothing=1$. Define
$$
 V_X=\sum_S a^{k-|S|}4^{|S|}u_S,\qquad
 V_Y=\sum_S b^{k-|S|}2^{|S|}u_S.
$$
One has $V_X\ge a^k$ and $V_Y\le(b/a)^k V_X$ termwise, since $b/a>1/2$. By (4), the right side of (5) is at most
$$
 1-\delta V_X+(1+\delta)V_Y+E_k/\sqrt m,
$$
where a valid finite choice, writing $H(L)$ for any expansion bound from (4), is
$$
 E_k=(k+1)\left[H(W)(H(U-4\,1\odot B)+4C)^k
 +H(M-W)(H(U-2\,1\odot B)+2C)^k\right].
$$
Choose $k$ so that $c=\delta-a^{-k}-(1+\delta)(b/a)^k>0$, then $m>(E_k/(ca^k))^2$. The upper bound is at most $-ca^k+E_k/\sqrt m<0$, a contradiction. These dimensions may be very large. This proves necessity in (1).

For sufficiency, a positive semidefinite completion tensors. In the other case fix any copy number $r$ and any signed extension of the product behaviour. Its diagonal matrix gives nonnegative values on spanned indicators by hypothesis and exactly the fixed-setting data. Add a sufficiently large positive multiple of the orthogonal projection onto $(V^{\otimes r})^\perp$. This leaves all fixed-setting data unchanged and makes every remaining indicator nonnegative, because there are only finitely many and each remaining squared projection norm is strictly positive. No consistency of the chosen multiples is needed.

## 6. Two binary settings on one side

Let $a_0,a_1$ denote Alice's assigned outcome bits. For each setting $y$ of Bob and outcome $z$ let $r_z=p_B(z|y)$ and $b_{iz}=p(1,z|i,y)$. A joint distribution of the two bits and this Bob outcome has a free entry $t_z$ for both bits one and Bob outcome $z$. Nonnegativity gives
$$
 \max(0,b_{0z}+b_{1z}-r_z)\leq t_z\leq\min(b_{0z},b_{1z}).
$$
Thus the sum $t=\sum_z t_z$ ranges over an interval $[l_y,u_y]$ obtained by summing endpoints. A common $t$ gives the same law of both bits for every $y$, by no signalling. Conditional on the bit pair one can then sample all Bob settings independently with the corresponding conditional laws (arbitrary on null pairs). This is a classical extension and gives an SPJQM.

Otherwise some $l_y>u_{y'}$. Let $c$ indicate the outcomes of $y$ for which $b_{0z}+b_{1z}>r_z$, and $d$ the outcomes of $y'$ where the minimum uses Alice setting zero, breaking ties consistently. The function
$$
 B=a_0d+a_1(1-d)-(a_0+a_1-1)c
$$
belongs to $V$. When the two bits coincide it is either $c$ or $1-c$. When they differ it is $d$ or $1-d$. Its expectation is $u_{y'}-l_y<0$. Apply (1). This also works on any such marginal subexperiment by lifting $B$ to the whole space.

## 7. No alphabet-independent cutoff

**Proposition.** For every positive integer $K$ there is a finite binary-outcome bipartite behaviour without SPJQM which admits fixed-setting JQM separately at all orders $1$ through $K$.

Set $R=2^{2K-1}$. For any binary experiment and any spanned indicator $B$ on $k\le K$ copies, view $2B-1$ as a multilinear function of the independent signs assigned to the settings on the $2k$ wings. Its monomials use at most one sign per wing. Fixing all other wings leaves an affine sign-valued function on the selected wing. Squaring and comparing the nonconstant coefficients shows it is constant or a single signed coordinate. Hence the linear coefficients of different settings on this wing, as functions on all other wings, have disjoint nonzero sets.

Each nonzero coefficient is a polynomial of degree at most $2k-1$, so it is nonzero on a fraction at least $2^{-(2k-1)}$ of those assignments. Indeed fix all variables outside a monomial of highest degree. Its coefficient survives every such fixing and at least one assignment of the remaining variables gives a nonzero value. Thus at most $R$ settings per wing occur in $B$.

Choose a power of two $h>R^2$ and the $h$ by $h$ Sylvester sign matrix $H$ with $H^t H=hI$. Give each side $h$ settings and use
$$
 p(a,b\mid x,y)=(1+abH_{xy}/R)/4,\qquad a,b\in\{-1,1\}.
$$
These probabilities are nonsignalling. Restricting Alice to any list of at most $R$ settings gives a classical behaviour. Pad the list to $R$ slots with dummies, choose one slot uniformly, and draw a fair sign $S$. For a real chosen slot $x$ assign Alice the sign $S$ there, and Bob $S H_{xy}$ on every $y$. Give Alice independent fair signs elsewhere. For a dummy choose everything independently and fairly. This realizes every required pair distribution. Applying such an extension separately in each copy to the settings used by $B$ shows $p^{\otimes k}(B)\ge0$. Here its contrast expansion uses only the restricted settings, so the expectation really is the same one. Section 5's projection construction applies at order $k$.

Conversely an SPJQM would give unit Gram vectors $u_x,v_y$ for the sign functions with inner products $H_{xy}/R$. Consequently
$$
 h^2/R=\sum_y\langle\sum_x H_{xy}u_x,v_y\rangle
 \le\sqrt{h\sum_y\|\sum_x H_{xy}u_x\|^2}=h^{3/2},
$$
a contradiction. The experiment depends on $K$. This does not give a single outside behaviour surviving all orders.


## 8. Position relative to earlier results

[Dowker, Henson and Wallden, Section 4](https://arxiv.org/abs/1311.6287) ask about strong positivity and independent composition. We use the fixed-setting all-copy specialization on the problem page. [Henson](https://arxiv.org/abs/1406.3281) obtains exclusions from two copies. [Boës and Navascués](https://arxiv.org/abs/1609.09723) and [Dowker and Wilkes](https://arxiv.org/abs/2011.06120) study composition at the functional level.

We specifically build on [Clawd, Iggulden-Schnell and Wren, Multi-DAC, pinned paper](https://github.com/Multi-DAC/releases/blob/8c7a65fba47992220ea080fafb9787f2c98363a9/quant-ph/all-copies-jqm-chsh/documentation/paper.tex). Their Lemma 3 uses the projection extension, Proposition 7 introduces parity randomization, and Lemma 12 uses flip averaging. Their Theorem 13 is for branching CHSH. Their final section leaves non-branching CHSH open. The fixed-setting constraints alone do not justify a slot-wise factorization there. Here the compatible separating tensor, the spectator estimate with nonuniform outcome probabilities and the common nonnegative coefficients in Section 5 replace that step. The argument gives a finite sufficient copy number for exclusion. The [same authors' bipartite SPJQM characterization](https://github.com/Multi-DAC/releases/blob/8c7a65fba47992220ea080fafb9787f2c98363a9/quant-ph/spjqm-bell-scenarios/documentation/paper.tex) is not needed for the proof.
