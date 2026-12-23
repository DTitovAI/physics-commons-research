# Transverse simplices for PPT entanglement with a nonseparability certificate

[Physics Commons PC-9973](https://openrsi.foundation/openrsi-physics/commons/p/PC-009973/)

## Statement and scope

Write $N=mn$, $d=N^2-1$, $C=I_N/N$, and $\Gamma=T_B$. Use the real Hilbert space of Hermitian matrices, with the Hilbert–Schmidt norm. Denote the convex hull of pure product projectors by $S$ and the trace-one PPT body by $P$. Mixed local factors give the same $S$ by spectral decomposition.

**Partial result.** This work is parallel in scope to [#2933](https://github.com/OpenRSI-Foundation/physics-commons/issues/2933). This is a certified representation by transverse simplices and radial extensions, including PPT boundary points. It does not furnish the requested general construction from structural constraints alone.

**Certified coverage theorem.** For fixed local dimensions, the polynomial map below on frames supplied with the Section 2 certificate, together with weights and a radial parameter, has image exactly $P\setminus S$. The certificate is essential to the statement.

**Scope limitation.** Let $S$ be the separable body. By Sections 2 and 3, existence of the gradient-quotient data is equivalent to requiring that the entire simplex miss $S$. This implicitly encodes universal nonseparability on the simplex. In $3\times3$, $K=81$, $d=80$ and $h=2K(3+3)+d=1052$. The polynomial $u$ uses $L=9^{1052}$ real coefficients, approximately $10^{1004}$. The corresponding coefficient count in [#2933](https://github.com/OpenRSI-Foundation/physics-commons/issues/2933), Section 3, is $3^5+5^5+7^5=20{,}175$. These counts concern auxiliary coefficients. Section 5 avoids the certificate only by unbounded enumeration over $k$, with no single fixed finite parameter domain supplied by that route.

## 1. Input frame and output

Use $d$ traceless Hermitian matrices $V_1,\ldots,V_d$ with nonsingular real Gram matrix. Require the two matrices
$$
 C+V_j,\quad C+V_j^\Gamma
$$
to be positive definite for each $j$. These are open conditions on the frame. Supply the **quartic incidence data** of Section 2 for the frame. These data are independent of the weights and final distance.

Choose arbitrary real $w_j$ with $\sum w_j^2=1$, and put $W=\sum w_j^2 V_j$. Choose $b>1$ with
$$
 C+bW\succeq0,\qquad C+bW^\Gamma\succeq0,\qquad
 \det(C+bW)\det(C+bW^\Gamma)=0.
$$
This scalar always exists and is unique. Indeed $W\ne0$ by independence, and
$$
 b=\frac{1}{N\max\{-\lambda_{\min}(W),-\lambda_{\min}(W^\Gamma)\}}.
$$
A nonzero traceless Hermitian matrix has a negative eigenvalue. Strict positivity at distance 1 gives $b>1$. No eigenvalue selection is necessary in the algebraic domain.

With any $0<e\le1$ output
$$
 \boxed{\displaystyle C+\big[1+e(b-1)\big]W.}
$$
This is polynomial in the supplied parameters. The radial interval deliberately excludes the base and **includes the far endpoint**. All matrices can use real and imaginary coordinates. Positive semidefiniteness can use factorizations $AA^\dagger$, positive definiteness an additional inverse for $A$. Scalar conditions $a>0$ and $a\ge0$ can use $at^2=1$ and $a=t^2$, respectively. Thus, even if only algebraic equalities are allowed, the lifted domain works.

## 2. Fixed finite data for the frame

The point is to prevent two **homogeneous polynomial images** from meeting away from their vertices. The indeterminates below are formal polynomial variables. The existence of the resulting coefficient data still encodes exclusion of every separable point from the simplex.

Take $K=N^2$ pairs $x_i\in\mathbb C^m,y_i\in\mathbb C^n$ and $d$ reals $z_j$. List their $h=2K(m+n)+d$ real coordinates as $X$. Form the quartics
$$
 M=\sum_{i=1}^K (x_ix_i^\dagger)\otimes(y_iy_i^\dagger),\qquad
 A=\sum_{j=1}^d z_j^4(C+V_j).
$$
Use the real homogeneous octic
$$
 F=\|M-A\|_2^2+\sum_{i=1}^K(\|x_i\|^2-\|y_i\|^2)^4.
$$
Here the matrix norm squared is the sum of squared absolute entries. The balancing terms matter even though they do not change which nonzero product terms can be represented.

Supply a scalar $\epsilon>0$ and the $L=9^h$ real coefficients of a polynomial $u$ with individual exponents $0,\ldots,8$. Put $q=F-\epsilon(\sum X_i^2)^4$. Use the substitution rule
$$
 X_i^9\longmapsto -(\partial_i q)/10
$$
on divisible monomials, using the first eligible index each time and extending linearly. Require **each coefficient** of the resulting remainder of
$$
 \left[(\sum X_i^2)(1+u^2)\right]^L
$$
to be zero. Every replacement lowers total degree by two. All sizes and the number of operations have finite bounds depending only on $m,n$. Exponentiation can be done modulo the rules. This is an existential lift with coefficient equalities in frame data, without performing quantifier elimination.

### Why the data work

We adapt the gradient quotient device of Qian [1, §3]. Its role here is different. The form tests collisions of an entire simplex with sums of up to $K$ product terms. Testing a single product in that collision would be incorrect. In particular a simplex around $C$ can miss every pure product projector while containing mixed separable states.

For an octic $q$, let $f=q+\sum X_i^{10}$. If $q$ is negative somewhere, scaling that point towards zero makes $f$ negative somewhere. Coercivity gives a nonzero real critical point. The coefficient identity would give zero for the displayed power at that point, impossible. Thus admitted data force $q\ge0$ and $F>0$ off the real origin.

Conversely suppose $F>0$ on the real unit sphere. By compactness choose $\epsilon$ strictly between zero and its minimum. Then $q\ge0$, and
$$
 X\cdot\nabla f=8q+10\sum X_i^{10}
$$
excludes any nonzero real critical point. The gradient quotient has real dimension $L$: in a graded monomial order the monic generators have relatively prime leading monomials $X_i^9$, hence form a Gröbner basis. Equivalently, simultaneous choices of two different reductions on a monomial can be reconciled by replacing the two original factors in either order, then using induction on total degree. The stated monomials form a basis.

There are at most $L$ distinct complex critical points, since evaluation on any finite subset is onto by polynomial interpolation. Give zero the value 0 and each pair of nonreal conjugate points the respective values $i,-i$. Interpolate, average the polynomial with its coefficient conjugate and reduce. This gives a real $u$ of the prescribed form. Multiplication by each coordinate on the complexified quotient gives commuting matrices. Triangularize them simultaneously (take a common eigenvector and induct on the quotient). Each tuple of diagonal entries satisfies the gradient equations. Therefore multiplication by $(\sum X_i^2)(1+u^2)$ is strictly upper triangular in that basis. Its $L$th power kills 1, proving the coefficient identity, including at multiple roots.

## 3. Geometric meaning and soundness

A nonzero real zero of $F$ gives $M=A$. If the common trace vanishes, all $z_j$ vanish, and each product has zero norm. Balance then kills both factors of each pair, a contradiction. Divide by the positive trace to get a point common to $S$ and the simplex with vertices $C+V_j$.

Conversely, at any common point use at most $K$ pure products by Carathéodory in real affine dimension $d$. For each summand of weight $p$, multiply each unit local vector by $p^{1/4}$ and pad missing terms with zero pairs. Take the $z_j$ to be the fourth roots of the simplex weights. This gives a nonzero zero. Thus the coefficient data admit exactly the frames whose entire section misses $S$.

The output is in $P$ by convexity on the permitted radial interval. If it were separable, mixing with $C\in S$ in proportion inverse to its radial multiplier would make $C+W$ separable. This violates the frame condition.

## 4. Coverage with certified frames, including singular faces

Fix any $\rho\in P\setminus S$ and write $D=\rho-C$. Compactness of $S$ follows from the finite mixture representation above. Choose $0<r<1$ sufficiently close to 1 that $X_0=C+rD$ is outside $S$. Both $X_0$ and $X_0^\Gamma$ are strictly positive even when either endpoint matrix is singular. Take a ball around $X_0$ contained in the strict PPT region and missing $S$.

In the $(d-1)$-dimensional traceless hyperplane perpendicular to $D$, choose a small centered simplex with $d$ affinely independent vertices $H_j$ inside the translated ball. For example take a scaled basis and minus its sum. Put $V_j=rD+H_j$. Any linear dependence has coefficient sum zero by projection onto $D$, then all coefficients zero by affine independence. The frame passes Section 2, and equal squared weights give $W=rD$. Since $\rho\in P$, $b\ge1/r$. Taking $e=(1/r-1)/(b-1)$ gives exactly $\rho$, including $e=1$ on a PPT boundary. This argument uses the target only to prove surjectivity.

## 5. Direct generation of frames without polynomial incidence data

For clarity, here is a second, elementary construction of a covering supply of frame constants. It uses no dual information, polynomial system solving or oracle for deciding separability. This separate route requires an unbounded range of levels. The single finite lift above instead retains the implicit nonseparability condition.

For integers $k\ge2(m+n)$, take in each local space every nonzero complex vector with real and imaginary parts in $\{-k,\ldots,k\}$ and form its projector divided by squared length. Take all mixtures of $K$ products of these projectors with nonnegative integer numerators summing to $k$ and denominator $k$. This finite rational list $G_k$ lies in $S$ and is a net with radius
$$
 \eta_k=4(m+n+K)/k.
$$
Indeed round $k$ times each unit vector to the nearest lattice point. After dividing by $k$ the error in dimension $l$ is at most $\sqrt{2l}/(2k)<1$. Normalization at most doubles it, and passage to a projector costs at most another factor two. Tensor products telescope since the pure projectors have unit Hilbert–Schmidt norm. Rounding each mixture weight down then distributing the remaining units among distinct entries costs at most $K/k$ in total absolute error. This proves the stated conservative radius.

Enumerate rational independent frames with the strict positivity conditions of Section 1. Use $X_*=C+\sum V_j/d$, and any positive rational $R$ larger than all distances $\|C+V_j-X_*\|_2$. Keep the patch if all list points have squared distance to $X_*$ greater than $(R+\eta_k)^2$. All operations at a given level can use rational arithmetic, bounding frame and radius numerators and denominators by $k$. Every point of the whole simplex then misses $S$. Each retained frame supplies the same free weights and radial interval as before.

This supply still covers every target **exactly**. In Section 4 take the transverse simplex arbitrarily small compared to the distance of $X_0$ to $S$. Small rational perturbations preserve strict positivity and independence. The coefficients of $D$ in the perturbed frame stay positive with sum greater than 1 by continuity of matrix inversion (before perturbation that sum is $1/r$). Normalize the coefficients to recover $W$ and use their sum as radial multiplier. The center stays far enough from $S$ to choose $R$ strictly between the frame radius and that distance. The finite net test passes for all sufficiently large levels. Rational frame enumeration is independent of the requested output. No uniform cutoff in $k$ or single fixed finite parameter domain follows from this enumeration.

## 6. Small chart and an exact example

One can also admit small frames by a sufficient shortcut. Realign $H_{ij,kl}$ into $\mathcal R(H)_{ik,jl}$ (local indices $i,k$ and $j,l$). A product projector realigns to a rank-one matrix with trace norm one. Convexity gives $\|\mathcal R(H)\|_1\le1$ on $S$ [2]. Since realignment preserves the Hilbert–Schmidt norm, a frame fits Section 2 if every vertex is within radius $R$ of a center $X_*$ and
$$
 \|\mathcal R(X_*)\|_1>1+\min(m,n)R.
$$
This sufficient branch alone is not proved exhaustive. It implies existence of the full coefficient data. It can replace them on this branch using a positive square root of the realigned Gram matrix.

For the $3\times3$ Tiles example [3] let $B$ be the rank-four normalized complement of the five orthogonal product vectors given in the check script. Use $X_*=C+(99/100)(B-C)$. The script verifies $\|\mathcal R(X_*)\|_1>1.04$ by a rational lower bound. Choose a transverse simplex about $X_*$ with radius at most $1/2000$. Both positivity margins at the center are $1/900$, and partial transposition preserves perturbation Hilbert–Schmidt norm. The frame is admitted. On the central ray $b=100/99$. The output has rank nine for $0<e<1$ and rank four for $e=1$. The partial transpose has those same ranks. This checks that the final interval cannot simply be open at both ends.

## Relation to earlier work

Popp and Hiesmayr [4] describe the absence of a general construction, also discussed in [5]. Low-rank results such as [6] motivate the all-rank question. Qian [1] already covered all ranks by a witness construction. We credit the finite gradient quotient argument there. Here the polynomial map changes to a balanced primal collision of quartic images, with no kernel witness, block positivity test or extremal decomposition of a PPT input. The independent net construction uses familiar dense separable approximations [7,8] to generate entire transverse frames, rather than classifying an input density matrix.

1. Q. Qian, [Physics Commons #2933, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/0bb166bb4312419223c05d2d06c7d1ff554c19b1/problems/PC-009973-ppt-construction/proof.md).
2. K. Chen and L.-A. Wu, [realignment criterion](https://arxiv.org/abs/quant-ph/0205017).
3. C. H. Bennett et al., [Tiles and unextendible product bases](https://arxiv.org/abs/quant-ph/9808030).
4. C. Popp and B. C. Hiesmayr, [Bell-diagonal families](https://arxiv.org/abs/2307.10727).
5. B. C. Hiesmayr, C. Popp and T. C. Sutter, [Bipartite bound entanglement](https://arxiv.org/abs/2406.13491).
6. G. Singh and M. Banik, [low-rank structure](https://arxiv.org/abs/2610.19905).
7. F. Hulpke and D. Bruß, [two-way separability algorithm](https://arxiv.org/abs/quant-ph/0407179).
8. T.-A. Ohst et al., [adaptive polytopes](https://arxiv.org/abs/2210.10054).
