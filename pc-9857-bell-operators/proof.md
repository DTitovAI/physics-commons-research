# Finite Alice-only tests for Bell violation, and a sharp outcome bound

Denis Titov · Independent researcher · PC-9857

## 1. Result and conventions

The [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9857) promises that a given tuple of POVMs realizes a prescribed joint-measurability hypergraph. We give a criterion on the tuple itself. No test of the promise is needed. Everything below is finite dimensional.

Let Alice's settings $x=1,\ldots,v$ have $a_x$ outcomes including a reference outcome 0. If some $a_x=1$, the answer is **no** under the stipulated all-input rule. Such a setting supplies just Bob's marginal, obtainable at any other setting. Otherwise form the following objects once for these alphabet sizes:
$$
\Omega=\prod_x\{0,\ldots,a_x-1\},\quad S=|\Omega|,\quad
r=1+\sum_x(a_x-1),\quad \ell=S-r,\qquad
d_\omega=(1,(\mathbf1_{\omega_x=i})_{x,i>0}).
$$
The pairs in such a subscript range over all settings and their **nonreference** outcomes. Write $D$ for the matrix of these rows. The all-zero string and single changes form a row basis $B_0$. Here $\ell\ge1$. Put
$$
A=(I,(M_{i|x})_{x,i>0}),\qquad A[u]=u_0 I+\sum_{x,i>0}u_{xi}M_{i|x}.
$$

**Precomputation of a finite list.**

1. Work with heights $c\in\mathbb R^S$ vanishing on $B_0$, thus with $\ell$ free entries. For every row basis $B$ put $u_B(c)=D_B^{-1}c_B$. The residual forms are $c_\omega-d_\omega u_B(c)$.
2. Intersect every $\ell-1$ independent residual hyperplanes, taking both ray directions on each line (for $\ell=1$ take both half-lines). At a candidate $c$, call a basis feasible if **all its residuals are nonnegative**. Keep the oriented ray if the residuals vanishing at $c$ from feasible bases have rank $\ell-1$ on the free entries. Use one rational representative per ray. Denote these by $c_j$. Let $U_j$ be the distinct $u_B(c_j)$ from feasible bases.
3. List the vertices $\beta$ of the polytope
$$
\beta_j\ge0,\qquad \sum_j\beta_j=1,\qquad \sum_j\beta_j c_j=0.             \tag{1}
$$
Each has support $J_\beta$ of size at most $\ell+1$, by linear dependence. $J_\beta$ indexes heights and is unrelated to the promised hypergraph.

**Theorem 1 (fixed operators).** Alice is Bell-violating in the sense of the card if and only if **at least one** of the following systems, one per vertex of (1), is infeasible. Unknowns are Hermitian matrices $Y_j$ on Alice's original space for $j\in J_\beta$:
$$
Y_j\succeq A[u]\quad(u\in U_j),\qquad
\sum_{j\in J_\beta}\beta_jY_j\preceq 0.                                 \tag{2}
$$

These are linear matrix inequalities with scalar coefficients precomputed from Alice's alphabet. There is no variable for Bob or for the shared state. An equivalent maximization with a strict positive witness and no duality gap is given below. One may combine the tests in a single block-diagonal feasibility problem. This is a mathematical criterion, with exact semialgebraic decision for algebraic input. An inconclusive numerical SDP solver is not an infeasibility certificate.

A witness needs at most $\ell+1$ Bob settings, each with at most
$$
T=\max_j |U_j|\ \le\
\frac{\big(\sum_x(a_x-1)\big)!}{\prod_x(a_x-1)!}-\ell+1               \tag{3}
$$
outcomes, in dimension at most $\dim H_A$. The setting count is known. We derive it alongside the outcome result to make the reduction explicit. We also prove that $T$ is sharp for revealing nonlocality of arbitrary no-signalling tables by processing Bob's recorded outcomes, even allowing simultaneous different processings of one setting. For three binary Alice inputs $T=3$ and this last sharpness holds already for two-qubit data. Processing a fixed table is a different question from designing new measurements on a given quantum state.

## 2. A common hidden distribution

Use no-signalling coordinates $v_{b|y}$ consisting of Bob's probability of $b$ at $y$, followed by the joint probabilities with each nonreference Alice event. Their sum over $b$ is $s$, the normalized Alice vector independent of $y$, with $s_0=1$. Every such $v=v_{b|y}$ belongs to the cone of rows of $D$: for nonzero mass use the product of the conditional Alice marginals times the mass. The zero vector is automatic. Define
$$
Q(v)=\{q\ge0:D^\top q=v\}.
$$
These sets are compact because the first coordinate fixes total mass. A local model exists exactly when there is a **common** $q$ in all the Minkowski sums $\sum_b Q(v_{b|y})$. One direction groups deterministic strategies by Alice string. For the converse divide each decomposition by $q_\omega$ where positive to get Bob's conditional probabilities, then sample responses to all Bob settings conditionally independently.

For any cost $c$ the minimum of $c\cdot q$ on $Q(v)$ is
$$
f_c(v)=\max_{u:\,Du\le c}u\cdot v.                                     \tag{4}
$$
This is ordinary linear programming duality. The polyhedron is nonempty, has no lines, and the optimum is attained at a vertex, exactly one of the feasible basis values (possibly represented more than once). By separation, a point in the affine fiber $D^\top q=s$ belongs to the sum for $y$ exactly when
$$
c\cdot q\ \ge\ \sum_b f_c(v_{b|y})\quad\text{for all }c.                 \tag{5}
$$
The fiber can initially use signed $q$. The inequalities themselves ensure membership and hence positivity. Shifting $c$ by $D t$ shifts both sides equally, justifying the gauge on $B_0$.

## 3. Why just these rays suffice

For any height $c$ in the gauge take the cone of heights retaining feasibility of **every** basis feasible at $c$. This closed polyhedral cone contains $c$ and is pointed. Indeed a lineality vector has zero residuals for a full basis, hence is affine on all rows, hence zero in gauge.

For each $v$ there is an optimal basis $B$ at $c$ such that $v$ lies in the cone of its rows. To see this, take an optimal dual vertex in (4), express $v$ by nonnegative coefficients on tight rows by primal optimality, reduce the support to independent rows by removing dependencies, and complete it within the tight rows to a basis. That representation stays optimal on the entire retaining cone: the basis is feasible and its rows remain tight. Thus $f_{c'}(v)=u_B(c')\cdot v$ is linear in $c'$ throughout this cone. The basis may depend on $v$.

Every extreme ray of the retaining cone is cut out by $\ell-1$ independent tight residuals of retained bases, all feasible there. It therefore appears in Step 2. Conversely, the tight feasible residual test singles out an extreme ray of the retaining cone at the candidate itself. Since a pointed polyhedral cone is generated by its rays, (5) for the listed directions implies (5) everywhere. This argument includes ties, lower-dimensional cones, zero probabilities and degenerate bases.

Set $F_j=\max_y\sum_b f_{c_j}(v_{b|y})$. In the fiber the entries $q_{\Omega\setminus B_0}$ are free, the remaining ones being fixed by $s$. Thus the finite system $c_j\cdot q\ge F_j$ is feasible precisely when
$$
\sum_j\beta_j F_j\le0\quad\text{for every vertex in (1)}.               \tag{6}
$$
This is the inequality alternative of Farkas followed by normalization. If a dependence had more than $\ell+1$ positive entries at a vertex, a nonzero perturbation preserving the equations would work in both directions.

For a strict failure of (6), choose a maximizing $y$ for each $j$ and, for each outcome $b$, a maximizing $u$ from $U_j$ in (4). Merge outcomes with equal chosen $u$. Give each $j$ its own Bob setting, allowing separate processings of repeated choices of $y$. The resulting inequality is
$$
\mathcal B_\beta=\sum_{j\in J_\beta}\beta_j\sum_{u\in U_j}u\cdot v_{u|j}\le0. \tag{7}
$$
Unused outcomes can carry zero effects. Validity follows also on a deterministic string $\omega$ from $d_\omega u\le c_{j,\omega}$ and (1). This proves the simultaneous setting and outcome reduction. Conversely a local behavior stays local under all such processing.

## 4. Eliminate the state as well

For a fixed $\beta$ maximize
$$
\sum_j\beta_j\sum_{u\in U_j}\mathrm{Tr}(A[u]\,X_{ju}),\qquad
X_{ju}\succeq0,\quad\sum_u X_{ju}=R\ (\text{every }j),\quad
\mathrm{Tr}R=1.                                                         \tag{8}
$$
Only the support of $\beta$ is used. The $X$ are the states on Alice conditioned on Bob outcomes, with their probabilities included. Any quantum experiment gives such matrices. Conversely purify the common $R$ in an eigenbasis using Schmidt coefficients $\sqrt{\lambda_i}$. On a copy of its support take Bob effects $(R^{-1/2}X_{ju}R^{-1/2})^\top$. They are positive and sum to identity there. Each $X_{ju}$ is supported there since $0\preceq X_{ju}\preceq R$. Partial tracing the purification against these effects gives exactly $X_{ju}$. Thus (8) is the attainable quantum maximum for (7).

Treat $R$ as a free Hermitian variable, positive automatically. Multipliers $\beta_jY_j$ for the common-sum equalities and $\lambda$ for the trace give the dual
$$
\min\lambda,\qquad Y_j\succeq A[u],\qquad \sum_j\beta_jY_j=\lambda I.
$$
The primal is compact and strictly feasible with $R=I/\dim H_A$ and equal positive pieces per setting. The dual is feasible by taking all matrices the same large scalar identity. Finite-dimensional semidefinite duality with strict feasibility gives attainment and equality. Consequently a nonpositive maximum implies (2), including at zero. Conversely (2) bounds (8) by $\mathrm{Tr}(R\sum_j\beta_jY_j)\le0$. This proves the test for ordinary Bell violation.

## 5. All Alice settings

Take the card's stated condition of non-eliminability by normalization and no-signalling. Fix a strict violation with excess $\gamma>0$. Bob has some setting with two outcome labels. Choose them and two labels for each Alice input. On deterministic behaviors form the mixed difference of the functional by varying Alice's chosen response at $x$ and Bob's chosen response at that fixed setting, holding everything else fixed. If a functional could be written without $x$ on the no-signalling affine space, that difference would vanish. This includes any use of Bob's marginal.

For each $x$ add $\epsilon$ times the joint probability of its first label and Bob's first label, with a sign reinforcing the existing mixed difference (either sign at zero). This changes its own difference by $\pm\epsilon$ and all the other chosen differences by zero. Recompute the local bound over deterministic strategies. The quantum value and the bound change by at most $v\epsilon$ each, so $0<2v\epsilon<\gamma$ suffices. All settings are now essential to this linear functional, with the same experiment. This proves Theorem 1 under the precise definition even when some effects vanish.

This statement concerns elimination by the universal affine equations. It makes no assertion that every proper restriction of the data is local or that the violation requires a facet. For a stronger **facet** convention there is also a finite variant:

* In any original finite scenario, the pulled-back versions of (7) over all choices of settings and outcome maps, together with positivity, describe locality by Section 3. Local deterministic points span the no-signalling affine space. Indeed for each Alice row they allow arbitrary changes of one Bob label, and the rows span $\mathbb R^r$.
* A violated facet of the local polytope therefore occurs among those pulled-back inequalities up to positive scaling and affine identities. At most $\ell+1$ original Bob settings occur. For each retained setting, group its outcomes by their tuple of images in all its copies. There are at most $T^{\ell+1}$ groups. Dropping unused settings and merging these outcomes maps the local polytope onto the smaller local polytope. Since the functional factors through this map, the saturated face maps onto the corresponding face of codimension at most one, hence exactly one. Strict violation is preserved, and elimination of an Alice input downstairs would give elimination upstairs.
* One can thus enumerate facets on these bounded alphabets, keep those depending on all Alice inputs and run (8) with their arbitrary coefficients in place of $\beta_j u$. Dependence can be checked by solving linear equations on deterministic strategies. This gives a separate exact criterion if one requires a violated all-input facet.

## 6. Size of the outcome list

The points $d_\omega$ in the affine slice with first coordinate one are the vertices of a product of simplices of dimension $r-1$. At a non-affine height $c$, each vertex $u$ of $Du\le c$ corresponds to one full-dimensional lower cell, the convex hull of points in its contact set
$$
C(u)=\{\omega:d_\omega u=c_\omega\}.
$$
Indeed the supporting affine function is below all lifted vertices, and vertexhood is equivalent to its contacts spanning rank $r$. The lower boundary projected back gives a subdivision: the minimum height at each point is the minimum cost of a convex representation as in (4), and it is affine on each such cell. These cells cover the product, have disjoint interiors and contain every original vertex in their union. Each cell uses original vertices, all extreme. With only one full cell the height would be affine.

For $c=c_j$ the linear space of heights affine on all these cells has dimension one in the gauge. Its equations are precisely the vanishing feasible residuals from Step 2: choose a basis inside each contact set, then impose interpolation on the other points there. The ranks contributed by the cells thus satisfy
$$
\sum_{u\in U_j}(|C(u)|-r)\ge\ell-1.
$$
A cell with $b$ vertices can be triangulated using those vertices (for instance cone from a vertex over a compatible recursive triangulation of the opposite facets). There are at least $b-r+1$ simplices because one can traverse the connected facet-adjacency graph starting with $r$ vertices and add at most one new vertex per simplex. Connectivity follows by a generic segment through the interior. Each simplex has normalized volume at least one by the integer determinant in nonreference coordinates. The product's normalized volume is $(r-1)!/\prod_x(a_x-1)!$ by ordinary product volume. Summing the lower volume bounds proves (3).

## 7. Sharpness for processing arbitrary no-signalling data

Choose a retained $c$ with $T$ lower planes, and write $U$ and $V$ for the distinct vertices of the dual polyhedra at $c$ and $-c$, respectively. Give Bob two settings with these respective alphabets. Use the inequality
$$
L=\sum_{u\in U}u\cdot v_{u|1}+\sum_{w\in V} w\cdot v_{w|2}\le 0 .
$$
For every deterministic Alice string, the maximizing labels of each setting are exactly the incident cells, and the maxima sum to zero. Let $P_0$ be the average of **all** such tight deterministic strategies. The functional is nonconstant because the distinct planes differ on some row.

Here is the face argument in detail. A linear inequality on this affine space, with any constant absorbed into the first coordinate, can be written with coefficient vectors on each Bob label. If it is valid locally and tight at $P_0$, every one of the generating tight strategies must maximize it. Hence on each string all the incident first labels tie, independently of the second label, and conversely. Its first-setting maximum as a function of the string is affine on every $c$-cell. By Section 6 it is $\alpha c+D t$ for some scalar and vector. On each cell the spanning contacts determine the first coefficient uniquely as $\alpha u+t$. Tightness forces the second maximum to be $-\alpha c-Dt$ and its coefficients similarly $\alpha w-t$. This proves that $L$ defines a facet.

Now replace the first setting by **all** maps from $U$ to $T-1$ labels, as separately selectable settings, leaving the other setting intact. Consider any valid local inequality on that processed scenario tight at the image of $P_0$. Again every mapped tight deterministic strategy must maximize it. At a fixed string, the local bound optimizes Bob's labels independently for every copy. For each copy $k$ with map $\phi_k$, the coefficient of $\phi_k(u)$ must therefore achieve that copy's maximum on every string incident to $u$. The same spanning argument forces these pulled-back coefficients to be $\alpha_k u+t_k$. Two distinct $u$ have the same image, so $\alpha_k=0$. The copies now contribute only an affine function of the string. Tightness fixes the second coefficients to its negative, since every second cell also spans. Thus the entire pullback is an identity on the original no-signalling affine space.

There are finitely many processed-polytope facets. Each is either strictly slack at the image or pulls back to an identity. Consequently a sufficiently small perturbation of $P_0$ in the original no-signalling affine space increasing $L$ still has a local processed image. Such a direction exists by nonconstancy. If $T\ge3$ the list of maps includes singleton tests, so positivity of the processed table guarantees positivity of the original table. If $T=2$, instead take any CHSH-violating table on two settings of Alice, pad its other labels and inputs, and use two binary settings on Bob. One-outcome processing is trivial. This establishes sharpness in all cases. Stochastic maps give no advantage, as they are mixtures of deterministic maps. This argument concerns arbitrary no-signalling data. The next section gives quantum sharpness for a specific alphabet.

## 8. Three binary inputs and exact two-qubit thresholds

For three binary inputs the integer enumeration in `check.py` gives 58 row bases, 20 distinct residual hyperplanes, 208 oriented candidate rays, and finally 14 rays with two cells and 8 with three. There are respectively $11,24,48,84$ extreme dependencies with supports of sizes $2,3,4,5$. Thus 167 small families (2) suffice at **any** Alice dimension. The code computes null vectors by signed minors, tests tight ranks and enumerates one-dimensional positive kernels. This last step is exact because a normalized strictly positive vector on a support is extreme just when the kernel on that support is one-dimensional.

In bit coordinates one of the three-cell heights is $\max_i x_i-\sum_i x_i$, with opposite height $\max(0,\sum_i x_i-1)$. The two-setting inequality above becomes
$$
\sum_{i=1}^3 P(A_i,J=i)-\sum_{i=1}^3P(A_i,Z_+)-P(\overline{Z_+})\le0.        \tag{9}
$$
Here $A_i$ is Alice's plus event at input $i$, $J$ is Bob's three-valued setting and $Z_+$ the plus event of his other setting. The inequality itself is [Pironio's Eq. (3)](https://arxiv.org/abs/1402.6914) after exchanging parties, taking his first binary event to be $\overline{Z_+}$ and using normalization. Deterministically, if $Z_+$ occurs the first sum is bounded by the second, and otherwise it is bounded by one.

Use $|\Phi^+\rangle=(|00\rangle+|11\rangle)/\sqrt2$. Take three coplanar unit vectors $n_i$ at angles $0,120,240$ degrees in the equator perpendicular to $z$. With $\sigma$ the Pauli vector and $0\le t\le1$ set
$$
M_{+|i}=\tfrac12(I+t((3n_i-4z)/5)\cdot\sigma)^\top,\qquad
N_{J=i}=(I+n_i\cdot\sigma)/3,\qquad N_{Z_+}=(I+z\cdot\sigma)/2.
$$
Complements define the other binary effects. The trine sums to identity. The transpose is in the Schmidt basis. The identity $\langle C\otimes B\rangle=\mathrm{Tr}(C^\top B)/2$ gives
$$
P(A_i)=P(Z_+)=1/2,\quad P(J=j)=1/3,\quad
P(A_i,J=j)=\frac{1+3t(n_i\cdot n_j)/5}{6},\quad
P(A_i,Z_+)=\frac{1-4t/5}{4}.
$$

**Original table.** The excess in (9) is $9t/10-3/4$. At $t=5/6$, draw a uniform label $j$ and independent fair bit $b$ for $Z_+$. For $b=1$, Alice's plus probabilities are $1/2$ at $i=j$ and zero elsewhere. For $b=0$, they are one at $i=j$ and $3/4$ elsewhere. These reproduce all displayed probabilities. At zero there is a product model, so interpolation shows locality exactly through $5/6$.

**All binary processings together.** It suffices to keep the three binary questions $B_j=\{J=j\}$ as different settings along with $Z_+$. Complements, constants and randomizations follow locally. At $t=10/11$ draw a string of three Alice bits. Give each of $000,111$ mass $13/44$, and each other string mass $3/44$. Output $Z_+$ if fewer than two bits are one. On mixed strings answer $B_j$ by bit $j$. On $111$ use probability $7/39$ for each question, and on $000$ use $10/39$. Bob's responses may be conditionally independent. Then $P(B_j)=1/3$, $P(A_i,Z_+)=3/44$, and $P(A_i,B_j)=7/132+ (9\ \text{if }i=j,\ 3\ \text{otherwise})/44$, precisely the required entries. Interpolate downwards. Conversely for $i\ne k$ the deterministic inequality
$$
P(A_i,B_i)-P(A_k,B_i)\le P(A_i,Z_+)+P(\overline{A_k},\overline{Z_+})
$$
has excess $11t/20-1/2$, proving the second exact threshold. Thus for $5/6<t\le10/11$ no simultaneous binary processing of these data reveals the violation. At the upper endpoint the original excess is $3/44$.

This is a single local model for all those binary questions, whose hidden answers are not required to form a ternary partition. Imposing such a partition would reinstate the original measurement. The example does not rule out a violation with other, newly designed binary POVMs.

## 9. Two-input normalization check

For two binary inputs take $E,F$ to be the nonreference effects. The only free height is on $11$. At heights $+1,-1$ the two lists of operator planes are respectively $\{0,E+F-I\}$ and $\{-E,-F\}$. The only dependence gives equal weights. Equations (2) ask for a matrix $G$ with
$$
0,\ E+F-I\preceq G\preceq E,\ F.
$$
Indeed take $G=Y_+$ in one direction and $Y_-=-G$ in the other. The four matrices $G,E-G,F-G,I-E-F+G$ form a joint POVM. Conversely any joint POVM gives such a $G$ by taking the $11$ effect. This recovers the binary-pair criterion and checks the direction and gauge of the semidefinite test.
