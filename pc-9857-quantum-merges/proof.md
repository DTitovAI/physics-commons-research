# Sharp Bob outcome counts for recorded quantum correlations with every Alice input necessary

## 1. Claim and scope

Fix $v\ge2$ Alice inputs of arities $a_x\ge2$. A processing chooses an original Bob setting and maps its recorded label to a new label. The same source setting can be used in many different ways as separate settings. Locality of the resulting table requires one model for all these settings together. The model need not realize the different maps as functions of a common original Bob answer. Shared randomness and local randomization are allowed. No conditioning on successful events is allowed.

Use the finite integer $T$ of [the earlier solution, §§1–3 and 6–8](https://github.com/OpenRSI-Foundation/physics-commons/issues/2859), defined below. That work gave the upper bound and its sharpness for no-signalling data, with quantum sharpness for three binary Alice inputs.

**Theorem.** For every such Alice alphabet, $T$ is the least uniform upper bound on the number of outcomes per processed Bob setting sufficient to reveal nonlocality in any given nonlocal finite-dimensional quantum table. This remains true when the lower-bound examples must satisfy all the following conditions.

* Every proper restriction of Alice's input list is local even with the original Bob measurements.
* There are just two original Bob inputs. The first has $T$ outputs. All its single-pair mergers, taken together with the intact second measurement, admit one local model. This includes all further maps to fewer than $T$ outputs on either setting.
* The example has strictly positive joint probabilities, a violated facet depending on every Alice input, and positive quantitative margins for the violation and for the stated localities. Each quantum space can have dimension at most $S+2$, where $S=\prod_x a_x$.

The first two properties concern the behavior itself. They imply the all-input requirement on the functional in [PC-9857](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9857). We take a worst case over quantum tables with the given alphabets. Changing Bob's POVMs on the underlying state is outside this claim. No lower bound for each prescribed Alice tuple, dimension, or compatibility hypergraph is asserted. The earlier operator criterion is separate.

## 2. Cells and the upper bound

For every word $\omega$ of Alice answers write the row
$$
d_\omega=(1,(\mathbf 1_{\omega_x=i})_{x,i>0}),\qquad
r=1+\sum_x(a_x-1),\qquad \ell=S-r .
$$
Take 0 as the reference answer on each input. The matrix $D$ of these rows has rank $r$ by the zero word and single changes. Call any height $Dq$ additive. Work modulo additive heights, for instance by setting the height to zero on these $r$ basis rows.

Given a height $c$, let $U(c)$ be the vertices of $Du\le c$. Call the words tight at $u$ its cell $I_u$. They span rank $r$. Conversely every feasible plane with that rank is a vertex. Every word occurs in a cell. Indeed its row is exposed in the product of simplices, so an affine minorant can touch there by using a sufficiently large penalty for different answers. The resulting nonempty face contains a vertex since the polyhedron has no lines.

Retain a nonadditive $c$ if the space of heights additive separately on each $I_u$ is exactly
$$
\operatorname{im}D+\mathbb R c.                                             \tag{1}
$$
Use one representative per oriented ray modulo additive heights. This is finite and effective. For any row basis $B$ form $u_B(c)=D_B^{-1}c_B$ and all residuals $c_\omega-d_\omega u_B(c)$. For each feasible basis at $c$, requiring that its zero residuals also vanish at $h$ says precisely that $h$ is additive on the corresponding cell. Thus (1) is rank $\ell-1$ of these equations in the gauge. Enumerate both directions on all lines cut out by $\ell-1$ independent residual forms, including the whole one-dimensional space when $\ell=1$, and test feasibility and rank. Define
$$
T=\max_{\text{retained }c}|U(c)|.
$$
A nonadditive height has at least two cells. The argument below also gives existence of retained rays.

For completeness, here is the earlier upper bound. Let $v_{b|y}$ give Bob's probability of outcome $b$ at setting $y$ and the joint probabilities with each nonreference Alice event. The sum over $b$ is the common Alice vector $s$. Write $Q(v)=\{q\ge0:D^\top q=v\}$, nonempty by taking the product of the conditional Alice marginals times the mass (or zero), compact by the first coordinate. Locality is equivalent to a common $q$ in the sums $\sum_b Q(v_{b|y})$ for all $y$. A decomposition gives Bob's responses conditioned on Alice's word by division by its positive mass, and a local strategy conversely gives all decompositions.

In the affine fiber $D^\top q=s$, separation and finite linear programming duality express this condition as
$$
c^\top q\ \ge\ \sum_b f_c(v_{b|y}),\qquad
f_c(v)=\min_{p\in Q(v)}c^\top p=\max_{u\in U(c)}u^\top v                 \tag{2}
$$
for all $c,y$. Shifting by an additive height changes both sides equally. In the gauge, the cone retaining feasibility of all bases feasible at a given $c$ is pointed. A line in it would have identically zero residuals even for one basis. Each extreme ray satisfies the retained rank test because its active constraints already have rank $\ell-1$. Taking any nonzero $c$ gives such rays. For each $v$, an optimal vertex has $v$ in the nonnegative cone of its tight rows by duality. Reduce a representation to independent rows by eliminating dependencies and complete these to a basis of tight rows. The same representation stays optimal throughout the cone since the plane of that basis stays feasible. Thus $f_c(v)$ is linear there as a function of height, also on ties. It suffices to use the retained rays in (2).

For each retained ray and each $y$ group labels $b$ by one maximizing vertex in (2). The value is unchanged since each grouped sum still has the chosen maximizer. Taking these processings together preserves every required inequality, hence preserves nonlocality with at most $T$ outcomes per setting. This proof uses only no-signalling.

## 3. Keeping every Alice input active at the maximum

An input is inactive if the differences in $c$ on changing its answer are independent of the other answers. Equivalently an additive shift makes $c$ independent of this coordinate. Such a coordinate may be stripped. For a height independent of it, every full-rank contact must include every new label and the plane must use equal shifts on them, since otherwise only the highest shift could touch. Thus cells are products with the whole new alphabet. The restricted height stays retained by pulling any cellwise additive height back to the product. The cell count stays the same. Strip all inactive coordinates from a maximizer. At least two remain by nonadditivity.

Adjoin a stripped coordinate $z$ of its original arity to a retained height $c$. Fix $u_0\in U(c)$ and set
$$
c'(\omega,0)=c(\omega),\qquad c'(\omega,z)=d_\omega u_0\quad(z\ne0).
$$
Each vertex $u$ extends to a vertex with the same base plane and a shift $\min_\omega d_\omega(u_0-u)$ on each other layer. The base contacts span there and at least one contact in each other layer supplies the additional rank. These vertices are distinct. For $u_0$ the extension touches every word in every nonzero layer.

If $h$ is additive separately on the new cells, its restriction to the base is cellwise additive for $c$ by these extensions. Subtract a multiple of $c'$ and a base additive height to make it zero there. On the extended $u_0$ cell its additive representative is now zero on a spanning set of base words. Only the layer constants remain. That cell includes all nonzero layers in full, so the remaining height is globally additive. This proves (1) for $c'$. Old active inputs stay active on the base. The new one is active because $c-Du_0$ cannot be constant. Iterating gives the original alphabet with at least the original maximum cell count, hence exactly $T$, and every input active.

## 4. A square giving an exact quantum violation

Take such a $c$, write $U=U(c)$, $V=U(-c)$ and $t=|U|$, $m=|V|$. The construction also works with any retained height active on every input, using $t$ in place of $T$ for its first setting. Give Bob the two label sets $U,V$. The functional
$$
L(P)=\sum_{u\in U}u^\top v_{u|1}+\sum_{w\in V}w^\top v_{w|2}\le0       \tag{3}
$$
is valid because the two terms on a deterministic word are at most $c_\omega,-c_\omega$. Tight strategies choose any incident label at each setting independently.

There exists a two-input, two-level square with nonzero mixed difference. Otherwise the difference across any single change is invariant under all other changes, implying additivity by telescoping. Fix the other inputs and relabel the two levels of each selected input so that
$$
\delta=c_{00}+c_{11}-c_{01}-c_{10}>0 .
$$
The unique affine interpolation on the triangle omitting 00 is below $c$ at 00 by $\delta$, and likewise for 11. For $-c$ the corresponding omitted corners are 01 and 10. Each interpolation occurs as the restriction of a global vertex. Extend additively first, then subtract a sufficiently large multiple of the number of coordinates outside the selected sets of labels. This is additive, vanishes on the square, and makes the extension feasible off it. The face imposing the three equalities is nonempty and pointed, so it contains a vertex with exactly that restriction.

For Alice denote the two binary signs by $A_1,A_2$, with $+$ for bit 0. Choose Bob's $B_1=+,-$ labels missing 00 and 11 respectively, and $B_2=+,-$ missing 01 and 10. On these restricted strategies,
$$
-L=\delta\left(\tfrac12+
(A_1B_1+A_2B_1+A_1B_2-A_2B_2)/4\right).                                  \tag{4}
$$
Indeed the negative score counts the missed corners times $\delta$. Deterministic strategies span the normalized no-signalling affine space, by independent variation of one input on each side and taking mixed differences. Thus (4) holds in expectation on the restricted table. Use the state $(|00\rangle+|11\rangle)/\sqrt2$, Alice observables $Z,X$ and Bob observables $-(Z+X)/\sqrt2,-(Z-X)/\sqrt2$, with zero effects for unused outcomes and deterministic other inputs. The diagonal Pauli correlations are one and the cross correlations zero. This quantum point $Q$ satisfies
$$
L(Q)=\delta(\sqrt2-1)/2 .
$$
Only the square step uses two qubits. The full construction below uses additional classical labels.

## 5. Two kinds of projection

Represent tables by a homogeneous constant 1, the nonreference singles and the joint probabilities for two nonreference outcomes. These are independent coordinates by the deterministic spanning argument above. For Bob arities $b_y$ the homogeneous dimension is $r(1+\sum_y(b_y-1))$. Every linear form on the columns can be written on a deterministic strategy as
$$
\sum_y d_\omega a_{y,z_y},
$$
absorbing constants and Alice-only terms into one setting. A form zero on every deterministic column is the zero form.

Define $P_0$ by choosing a word uniformly and at each Bob setting choosing uniformly among incident labels given the word. Then $L(P_0)=0$. Every original joint probability is positive. A spanning contact set contains each outcome of each input, since missing an outcome would impose a further affine equation.

**Deleting Alice inputs.** Any form vanishing on all tight strategies has the same value $k(\omega)$ for its first summand at all incident first labels, by varying that label alone. Its second summand then has value $-k(\omega)$ at all incident second labels. The first function is additive separately on each cell of $c$. By (1) it equals $\alpha c+Dq$. Spanning of contacts fixes the coefficients at every first label to $\alpha u+q$ and at every second label to $\alpha w-q$. The space of forms vanishing on these columns is therefore precisely the line of $L$, a nonzero form by (4). This gives a facet.

For an active Alice input $x$, some two first planes have different coefficients at that input. Otherwise the maximum of their values, $c$, would separate additively in $x$. Varying the two labels on Bob and the corresponding answer and reference answer at $x$ gives a nonzero mixed difference. Thus $L$ cannot be pulled back from the deletion of $x$. Any form vanishing on the projected tight columns would pull back to a multiple of $L$, necessarily zero, and the projection is surjective on deterministic strategies. Hence the projected columns span the entire smaller homogeneous space. Locality after any one deletion suffices for all proper restrictions.

**All single-pair mergers on Bob together.** Give Bob one setting per unordered pair of first labels, merging that pair alone by a map $\phi_y$ to $t-1$ labels. Also keep the second setting with all $m$ labels. In the image of $P_0$, given the word, the positive labels at a merger are the images of the incident first labels. We can sample answers at different mergers independently given the word, because the table specifies only one Bob setting at a time.

Consider a form vanishing on the deterministic columns allowed by this product of supports. At a fixed word, the summand for each setting is constant on its allowed answers. Denote this value by $k_y(\omega)$. At each merger it is additive separately on the cells of $c$. Thus $k_y=\alpha_y c+Dq_y$ and spanning gives $a_{y,\phi_y(u)}=\alpha_y u+q_y$. The two different planes identified by $\phi_y$ force $\alpha_y=0$. Thus the whole merger summand is independent of Bob's answer. The unmerged setting has value minus their sum on its contacts, hence is also additive there with the same coefficients for all labels by spanning. The form vanishes identically. This proves full homogeneous span for the enlarged scenario, including $t=2$.

Every deterministic map to fewer than $t$ outcomes factors through some single-pair merger. All such maps at once therefore admit a local model whenever the enlarged table does, including arbitrary maps of the intact setting. Randomized processing is a mixture of deterministic choices, which can be sampled locally. This conclusion requires locality of the entire enlarged table, a stronger requirement than locality at each merger separately.

## 6. A common quantitative margin

In any one of these projected scenarios, use the original word as a hidden variable even if an Alice input was deleted. Write $p_{\omega,y,b}$ for the mass of the word times the conditional probability of answer $b$ at setting $y$ in the projected $P_0$. Each positive entry is at least $\mu=1/(S\max(t,m))$. For homogeneous dimension $d$ take an invertible matrix $A$ of $d$ allowed deterministic columns as above. Record for column $i$ its word and answers. Set
$$
B=\max_{\omega,y,b}\sum_{j=2}^d
\left|\sum_{i:\,\omega_i=\omega,\ z_{i,y}=b}(A^{-1})_{ij}\right| .
$$
Index 1 is the homogeneous constant. For a normalized perturbation $\Delta$ in these coordinates with $\Delta_1=0$, add the signed weights $A^{-1}\Delta$ to the corresponding word and answer masses at each setting. Zero entries stay zero. Each positive entry changes by at most $B\|\Delta\|_\infty$. For each word the new totals agree across settings because each column changes each total equally. The sum of word totals is still one. Whenever all entries stay nonnegative, couple these conditional marginals independently at each word. This realizes the required perturbation by a local model, even if individual signed column corrections were negative.

We may take radius $\mu/B$ for each scenario with $B>0$. In any case $B\le d\,d!$ by the integer determinant and the cofactor expansion of the binary matrix. Write
$$
D_*=\max\left\{r\left(m+\binom t2(t-2)\right),\ 
\max_x(r-a_x+1)(t+m-1)\right\}.
$$
A simultaneous radius $R=\mu/(D_*D_*!)$ therefore works. It can be increased by using the actual inverse bounds. For $\eta=R/2$ put
$$
P=(1-\eta)P_0+\eta Q.
$$
Each projected coordinate differs from its baseline by at most $\eta$ since both endpoints are probabilities. Every projected scenario stays local with an additional radius $\eta$. Yet $L(P)=\eta\delta(\sqrt2-1)/2>0$. In particular, a further perturbation of the original normalized independent coordinates by less than this excess divided by the sum of absolute nonconstant coefficients of (3) preserves the violation. Each projection is a finite linear map, so all the properties hold in a relative neighborhood.

Realize the mixture with $S$ shared orthogonal classical word labels plus a two-dimensional block on each side. Put weight $(1-\eta)/S$ on each matching classical pair and weight $\eta$ on the entangled block. Alice's classical blocks give her word, Bob's give the stated conditional probabilities via diagonal effects. Use the square observables on the two-dimensional blocks. This proves the dimension and support assertions. The tuple has a nontrivial incompatibility hypergraph since the two Pauli measurements on the compressed block cannot be jointly measured. Deleting a setting may leave incompatible measurements even though the restricted table is local. With the maximizer of Section 3 the lower bound matches Section 2.

## 7. Explicit families and exact arithmetic

For $t\ge2$ binary inputs, take $c(x)=\max_i x_i$. Its planes are $x_i$ and the opposite planes are $-1,-\sum_i x_i$. Indeed at given bit means $p_i$, the minimum union probability is $\max_i p_i$ by nesting intervals, and the maximum is $\min(1,\sum_i p_i)$ by arranging consecutive intervals modulo one. These convex envelopes have precisely the indicated full-dimensional pieces. The count $t$ need not be the maximum over heights.

To see retention, subtract an additive height so a cellwise additive $h$ vanishes at zero and the unit words $e_i$. On the cell comprising zero and the words with $x_i=1$, the value on such a nonzero word is $\sum_{j\ne i}h(e_i+e_j)x_j$. On triples, comparing the three expressions forces the three pair values equal. Thus all pair values agree, also trivially for two inputs. The space in the gauge is one-dimensional, spanned by $\sum_i x_i-c(x)$. Every input is active.

[The exact check](check.py) enumerates saturated columns, verifies the sign identity with the second bit flipped, and computes independent columns by rational elimination. At each word one baseline answer vector and its single-setting variations suffice, since the homogeneous column is additive in Bob's settings. Each selected inverse is multiplied back against the original columns. The radius uses word-and-answer sums, with the same word retained after a deletion.

| $t$ | tight rank | simultaneous merger rank | merger radius | smallest deletion radius | admissible $\eta$ |
|---|---|---|---|---|---|
| 2 | 8 | 6 | 1/40 | 1/40 | 1/80 |
| 3 | 15 | 20 | 1/672 | 1/192 | 1/1344 |
| 4 | 24 | 70 | 1/5440 | 1/832 | 1/10880 |
| 5 | 35 | 192 | 1/38560 | 1/3360 | 1/77120 |

These sufficient weights are conservative. They concern a different family from the special two-qubit example in the earlier submission. See [comparison and limitations](review.md).
