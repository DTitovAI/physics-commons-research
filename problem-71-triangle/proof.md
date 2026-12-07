# A conditional-square inequality for nonlocality in the triangle

Denis Titov (DTitovAI) · 7 December 2026 · Computational proof for review

## Statement

Three independent sources $\alpha,\beta,\gamma$ join $BC,CA,AB$, respectively. There is no input. Each experiment has four possible labels at each observer. A classical law has the form

$$
P(a,b,c)=\int A(a\mid\beta,\gamma)B(b\mid\gamma,\alpha)C(c\mid\alpha,\beta)
 \,d\mu_\alpha\,d\mu_\beta\,d\mu_\gamma.
$$

The measures and measurable stochastic kernels are arbitrary. There is no fourth shared random variable. Our conclusion is about the **observed** distribution. A competing classical implementation need not mimic the noise mechanism.

Start with the Elegant Joint Measurement (EJM) on three singlets. Its probabilities per ordered triple, in the order all equal, exactly two equal, all distinct, are $(25,1,5)/256$. The class sizes are $(4,36,24)$. Use three parameters, each between zero and one.

* At each source independently, replace its singlet with $I_4/4$ with probability $s$.
* At each detector independently, replace its label with a fresh uniform label with probability $t$. A replacement can leave the label unchanged.
* With probability $w$, replace the entire output by an independently uniform ordered triple. This defines a mixture of observed laws. No shared coin is given to the competing classical model.

**Theorem.** No classical triangle reproduces any such law in the closed region

$$
\frac{t}{59/2500}+\frac{w}{297/5000}+\frac{s}{353/10000}\le 1.
$$

Independent detector replacement probabilities may differ, with $t$ interpreted as their maximum. For the separate affine family $p_v$ in Gitton and Renner, Eq. (C.4), the same inequality excludes **all** $14109/20000\le v\le 1$. We give sufficient bounds. We do not determine any exact critical noise rate.

## 1. A constraint with two copies of each source

Take two iid copies of each source, with the three pairs independent. For $i,j\in\{0,1\}$, sample

$$
 A_{ij}\sim A(\cdot\mid\beta_i,\gamma_j),\quad
 B_{ij}\sim B(\cdot\mid\gamma_i,\alpha_j),\quad
 C_{ij}\sim C(\cdot\mid\alpha_i,\beta_j)
$$

using independent local random seeds for all twelve nodes. This construction is available for every classical model above. It suffices throughout to condition by integrating independent coordinates in this finite product construction.

The following functions are arbitrary finite real tables. In the [certificate](submission/certificate.json), the two scalar tables $F,G$ are `pair` and `star`. Define

$$
 D=(A_{00},B_{00},C_{00},A_{11},B_{11},C_{11}),\qquad
 T=(A_{11},B_{10},B_{11},C_{01},C_{11}),
$$

$$
 G^\circ(a,T)=G(a,T)-\tfrac14\sum_{b=0}^3 G(b,T).
$$

The two halves of $D$ are independent with law $P$. The first output $A_{00}$ is independent of $T$, since the latter uses only $\alpha_0,\alpha_1,\beta_1,\gamma_1$ and separate seeds. For the symmetric laws in question, $A_{00}$ is uniform. Hence $\mathbb E G^\circ(A_{00},T)=0$.

There are two vector tables. Rows of `two` specify the components of $L$. Rows of `conditional` at key $c$ specify the components of $K_c$, with omitted keys denoting zero. Set

$$
 Y_i=(A_{ii},B_{i0},B_{i1},C_{0i},C_{1i}),\quad
 Z_i=(A_{0i},A_{1i},B_{i0},B_{i1}),\quad
 c=(C_{00},C_{01},C_{10},C_{11}).
$$

* Given $\alpha_0,\alpha_1$, the two $Y_i$ are iid, each using its own $\beta_i,\gamma_i$ and local seeds. Thus $\mathbb E[L(Y_0)\cdot L(Y_1)]$ is the expectation of the squared norm of a conditional mean.
* Given $\alpha_0,\alpha_1,\beta_0,\beta_1$ **and all four C seeds**, $c$ is fixed and the two $Z_i$ are iid. Their only remaining inputs are independent copies $\gamma_i$ and disjoint A and B seeds. Thus $\mathbb E[K_c(Z_0)\cdot K_c(Z_1)]$ is likewise nonnegative.

These arguments use the original product structure. In particular they do not assume that the inflated variables are independent merely upon observing $c$.

Write

$$
 H= F(D)+G^\circ(A_{00},T)-L(Y_0)\cdot L(Y_1)-K_c(Z_0)\cdot K_c(Z_1).
$$

For a law invariant under permuting the three parties and simultaneously relabeling all four symbols, let $q_i$ denote the **per-word** probability in class $i$. The $3\times3$ matrix $M$ sums $F$ over each pair of classes. Thus $\mathbb E H\le \mathbb E F(D)=q^\mathsf T Mq$.

Average $H$ over all $2^3$ independent source-copy swaps, $3!$ source-type permutations carrying their opposite parties along, and $4!$ simultaneous permutations of labels. The same expectation bound holds for each transformed $H$. A transformation gives an inflation with relabeled sources and kernels producing the same observable law. No symmetry of any hidden kernel is assumed and no mixture of classical models is required. We average **inequalities**.

For a deterministic assignment $x$ of all twelve outputs, write $g x$ for its transformation. Define

$$
 m=\min_x\sum_g 4 H(g x),\qquad B=m/4608.
$$

The group average is pointwise at least $B$. Consequently every classical law with the stated symmetries must satisfy

$$
 \boxed{\quad q^\mathsf T Mq\ \ge\ B.\quad}
$$

## 2. Finite integer witness

For any word $(a_0,\ldots,a_{d-1})$ its index is $\sum_j4^j a_j$. All arrays use zero-based indices. For a vector table the columns are indexed by words. The scalar tables each contain 4,096 signed integers. $L$ has 135 rows and 1,024 columns. The seven nonzero keys of $K$ are $0,1,5,6,20,22,27$, each with 256 columns. These literal factors make the conditional-square signs exact even after rounding during discovery.

[The orbit enumeration](audit.cpp) with [its reader](audit.py) and [the tensor enumeration](verify.py) give

$$
 m=-34409440256832,\qquad
 M=\begin{pmatrix}
 -209517011868 &141767571036 &0\\
 -2987450006340 &2296624282740 &11008621666824\\
 -2204595955872 &-16878822669384 &-75844336512
 \end{pmatrix}.
$$

The matrix is computed by summing entries, with no division by class sizes. The orbit enumeration in party-major order (row then column) visits 15,418 orbits, evaluating all 1,152 transformations including stabilizer multiplicities per representative. The visited set covers all $4^{12}=16,777,216$ assignments. One minimizer in that order is `110010100000`. The second implementation builds a tensor in a different order over every assignment and sums via transpositions, source swaps and party cosets. The two implementations agree on $m$ and the exact margin at $t=59/2500$.

For the signed 128-bit replay each Gram sum has magnitude at most $4096\cdot 10^{18}$ by input checks, while each scalar entry has magnitude at most $10^{15}$. Even after centering, multiplying by four and summing 1,152 times, the absolute bound is below $2^{86}$. The NumPy replay checks its own signed 64-bit bounds before Gram multiplication and before orbit aggregation. All probability calculations in the proof replays use rational arithmetic.

For $s=w=0$, the margin $B-q^\mathsf TMq$ at the original target $t=1/50$ is $646856919308481484407/16000000000000$. At $t=59/2500$ it is $3075883060275025039267970307/15625000000000000000000$. Both are strictly positive. Their magnitudes depend on our arbitrary table normalization.

## 3. Deriving the noisy law

Let $u=1-t$, $r=1-s$, and $(k_i,l_i)$ be $(9,3),(1,-1),(-3,1)$ in our class order. The noisy probabilities are

$$
 q_i=\frac{1}{64}\left[1+\frac{1-w}{4}
 \left(k_i r u^2+l_i r^2(3+r)u^3\right)\right].
$$

Here is a finite proof of the source part. For each tetrahedral sign vector $d$ in $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$, the EJM ket has coefficient matrix $(I+d\cdot\sigma)i\sigma_y/\sqrt{8}$ with Pauli matrices $\sigma$. This agrees up to phase with [Gitton and Renner, Eqs. (2.5)–(2.7)](https://arxiv.org/abs/2510.15143). Each party takes the right half of one source and the left half of the next, cyclically. Each source density is $r|\psi^-\rangle\langle\psi^-|+(1-r)I_4/4$.

[The Born-rule check](born.py) verifies orthonormality and contracts these matrices directly for all 64 outcomes at $r=0,1/3,2/3,1$. The calculated probability and the displayed expression at $t=w=0$ are polynomials of degree at most three in $r$. Equality at the four points proves identity. Gaussian-integer numerators and explicit denominators suffice for all 256 comparisons.

To include readout noise, $k_i$ equals the sum over the three pairs of $4\mathbf 1_{a=b}-1$. Each summand has zero mean in either member of its pair. The function $l_i$ has zero mean in each one of the three outputs separately, since $3+3(-1)=0$ and $2(-1)+2=0$. Independent replacement therefore scales the two contributions by $u^2$ and $u^3$. Whole-triple replacement scales both by $1-w$.

## 4. Certifying the continuum

Put $t=(59/2500)x$, $w=(297/5000)y$, $s=(353/10000)z$ and $h=1-x-y-z$. Homogenize $q_i$ to degree seven using $J=x+y+z+h$, replacing $1-t,1-w,1-s$ by $J-t,J-w,J-s$. The constant term inside the brackets becomes $J^7$, the pair term gets a factor $J^3$, and $3+r$ becomes $3J+r$. Denote the homogeneous numerators including the division by 64 by $Q_i$.

[The rational polynomial check](region.py) expands $BJ^{14}-Q^\mathsf T M Q$. Divide each monomial coefficient by its degree-14 multinomial coefficient. Every one of the 680 resulting Bernstein coefficients is strictly positive. Their minimum is

$$
 317634074794733787784496783600007/4096000000000000000000000000.
$$

The Bernstein basis is nonnegative and sums to one on the simplex. Thus the margin is strictly positive everywhere, including the faces. The three individual maxima correspond to separate vertices.

If replacement rates $t_j$ differ, apply independent local replacement of rate $(t-t_j)/(1-t_j)$ at detector $j$ to reach $t=\max_j t_j$. This preserves uniform triples and maps any classical implementation to a classical implementation. The equal-rate exclusion therefore implies the unequal-rate claim.

Finally, on the affine family the probabilities are $v(1/8,0,1/48)+(1-v)(1,1,1)/64$. The EJM point has $v=3/4$. Mixing it with a uniform triple at $w=297/5000$ gives $v_0=14109/20000$. The quadratic margin on $[v_0,1]$ has Bernstein coefficients

$$
 4034785929061851/20480000000,\quad
 1130277048947311/1280000,\quad 75860674387/48.
$$

All are positive. This last check includes the range above $3/4$ without assuming monotonicity under shared randomization.

The [linear comparison](linear/README.md) explains what the conditional squares add. [Replay instructions and scope](README.md) distinguish this proof from a benchmark-format certificate.
