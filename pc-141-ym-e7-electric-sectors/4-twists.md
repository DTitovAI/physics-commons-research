# 4. A Wilson check on short periods and electric twists

The estimates here are independent of any gap assumption. Write $d=\dim G$ and use the invariant metric from $\|X\|^2=\operatorname{Tr}(d\rho(X)^*d\rho(X))$. The action per plaquette without the coefficient $b$ is
$$
 A(U)=D-\operatorname{Re}\operatorname{Tr}\rho(U)=\tfrac12\|I-\rho(U)\|_{\rm HS}^2 .
$$
Its square root is proportional to a bi-invariant chord distance. Its quadratic part at the identity is $\|X\|^2/2$. Let $v=nV$ be the number of sites of a periodic four-rectangle and put $l=3(v-1)$. Here and in section 5 we allow any positive side lengths. Each positive link is counted separately even at periods one or two. The seam gluing follows by the same endpoint integration also on a one-site spatial cycle, where a gauge transformation acts on the loop by conjugation.

For $c\in Z(G)^3$ let $Z[c]=\operatorname{Tr}(U_c S^n)$, where $U_c$ implements the seam shift of section 1. In particular $Z[1]$ has **no projection onto a single sector**. The gluing twists one temporal seam. It inserts a central multiplier on each time-space plaquette closing both corresponding directions and nowhere else. Choose the orientation so the zero-cost holonomies obey $[H_0,H_i]=c_i$ and $[H_i,H_j]=1$ in space. Reversing the convention conjugates the character in the Fourier formula and leaves the estimates unchanged. The nonnegative twist integrals and their sector Fourier transform are standard, see [von Smekal, section on electric flux](https://arxiv.org/pdf/1205.4205). They use seam shifts in a given theory, not a change of global form.

**Wilson bounds.** For $d>3$ there is a constant $C$ depending only on $G,\rho$ such that for all rectangles and $b\ge0$
$$
 e^{-Cv}\le Z[1]\,(1+b)^{d(3v-1)/2}\le e^{Cv}. \tag{11}
$$
For defining SU(3), every $c\ne1$ obeys
$$
 e^{-Cv}(1+b)^{-4}\le\frac{Z[c]}{Z[1]}
       \le e^{Cv}(1+b)^{-4}. \tag{12}
$$
The constant may be enlarged between statements. By character projection this implies for every one of the 27 SU(3) characters
$$
 \left|\frac{\operatorname{Tr}(\Pi_\chi S^n)}{Z[1]}-\frac1{27}\right|
 \le\frac{26}{27}e^{Cv}(1+b)^{-4}. \tag{13}
$$
Thus the fractions tend to equality even for varying rectangles with $v=o(\log b)$. This is a statement on thermal traces. Section 3 concerns a different question about the **lowest** eigenvalues. We do not identify the two regimes. [Section 5](5-coefficients.md) computes the fixed-rectangle coefficient.

## 4.1. Four group elements suffice for the bound

Define
$$
 J_c(t)=\int_{G^4}\exp\left(-t\sum_{i<j} A([H_i,H_j]z_{ij}^{-1})\right)\prod_i dH_i,
 \qquad z_{0i}=c_i,\quad z_{ij}=1\quad (0<i<j).
$$
Write $\alpha(t)=\int e^{-t A(h)}dh$. Faithfulness, compactness and the nondegenerate minimum give $\alpha(t)\asymp(1+t)^{-d/2}$ and balls of radius $(1+t)^{-1/2}$ have measure at least a positive constant times the same power.

Here is the reduction from [the SU(2) estimate, section 2](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/1966efbd4fca0e095c292da37962be9c260d9578/pc-141-ym-e1-thermal-resolution/2-trace.md), with the changes for twists. Gauge fix a rooted tree. In each new dimension include every nonclosing link in that direction and the previous tree at height zero. In the base layer retain the preceding coordinates. At each higher layer exchange all horizontal links for the mixed plaquettes just below them. Exchange the closing links other than the one at the base origin for the wrapping plaquettes over the previous tree, working outward. Every step preserves Haar by translation or inversion. This leaves four based closing links $H_i$ and $l$ independent retained plaquettes. None of the retained faces closes both of its directions. When a side has length one there are no new height layers.

The full sheet of each direction pair has the commutator as boundary word. Multiplying conjugated plaquettes cancels its internal edges, and the prescribed central factor on the sheet appears once. The squared chord inequality costs at most $v$ times the sum of the face costs. Use half the action for the sheets and half for the retained plaquettes. Conversely set all closing links in a given direction equal to $H_i$, and all other links to the identity. Only double closings contribute to this reference action. Vary each of the $l$ remaining links within distance $(1+b)^{-1/2}$ of the reference, keeping the four anchors fixed. The new action is at most twice the reference action plus $C v/(1+b)$ by the triangle inequality. Thus
$$
 e^{-Cv}(1+b)^{-dl/2}J_c(2vb)
       \le Z[c]\le \alpha(b/2)^l J_c(b/(2v)). \tag{14}
$$
This uses unnormalized integrals with probability Haar. Powers of $2v$ arising from $J_c$ can be absorbed into $e^{Cv}$.

## 4.2. Local bounds around commuting and centrally twisted tuples

We give details for the possible singular strata. They also explain the absence of the rank-one logarithm for simple algebras of dimension greater than three. The convergence of the Lie-algebra matrix integral used below is a known result of [Austing and Wheater](https://arxiv.org/abs/hep-th/0103159). We give a local argument to extend the estimate to group tuples, including non-toral commuting tuples.

Let $h$ be any zero of the group action in $J_c$. The four adjoint maps commute because the commutators are central. Let $\mathfrak k$ be their common fixed algebra, $\mathfrak m=\mathfrak k^\perp$, $q=\dim\mathfrak m$, and $s=\dim Z(\mathfrak k)$, where the last center is the Lie-algebra center. There are local coordinates consisting of a conjugation variable of dimension $q$, four $X_i\in\mathfrak k$ and $3q$ real transverse coordinates $Y$, with bounded smooth density. In these coordinates the action is comparable, up to constants depending on the chart, to
$$
                |Y|^2+\sum_{i<j}\|[X_i,X_j]\|^2 . \tag{15}
$$

To verify this, before conjugation use $\exp(X_i+Y_i)h_i$, where $Y\in\mathfrak m^4$ is perpendicular to all vectors $((1-\operatorname{Ad}h_i)u)_i$. These vectors are the conjugation tangents for $u\in\mathfrak m$ and have dimension $q$. The inverse function theorem gives the chart after conjugating by $\exp u$. In the logarithms of the corrected commutators the linearization on $\mathfrak m^4$ is the curl with commuting coefficients $1-\operatorname{Ad}h_i$, up to signs. On each joint complex eigenspace it is exterior multiplication by a nonzero four-vector. Its kernel is the conjugation direction, so it is injective on the chosen $Y$-space. At $Y=0$ the corrected commutators are exactly those of the four $\exp X_i$ and lie in the subgroup with Lie algebra $\mathfrak k$ locally. Their logarithms have norms comparable to the bracket norms. Indeed compare $\exp(\exp(\operatorname{ad}X_i)X_j)$ with $\exp X_j$ using local bi-Lipschitz coordinates and the invertible factor $\int_0^1\exp(t\operatorname{ad}X_i)\,dt$ acting on $[X_i,X_j]$. Projecting the full defect onto $\mathfrak m$ controls $|Y|$ by injectivity of the derivative and uniform closeness to that derivative in a small chart. Subtracting the $O(|Y|)$ change then controls the $\mathfrak k$ defect. The reverse bound follows from smoothness. This proves (15).

The same argument for a commuting tuple in a compact Lie algebra uses $h_i+X_i+Y_i$ and the commuting skew operators $\operatorname{ad}h_i$. Now the defect at $Y=0$ is exactly $[X_i,X_j]$. All arguments concern the common fixed **algebra** and require no connectedness of the group centralizer.

For a simple ambient algebra and $q>0$ one has $q\ge2s$, strictly if $d>3$. In fact the center of $\mathfrak k$ acts faithfully on $\mathfrak m$ by skew operators, since it acts trivially on $\mathfrak k$ and the ambient center vanishes. Equality forces $s$ orthogonal rotation planes with linearly independent weights. The derived algebra of $\mathfrak k$ acts trivially on these planes since the commuting skew centralizer of all the rotations is abelian. This derived algebra would be an ideal, hence is zero. Distinct planes bracket to zero by the weight decomposition, as the sum or difference of two independent basis weights is neither a weight nor zero. Each plane together with its self-bracket is then an ideal by Jacobi. Simplicity forces a single plane and one center direction, giving $d=3$.

## 4.3. The homogeneous integral and the compact integral

Write $F(X)=\tfrac12\sum_{i<j}\|[X_i,X_j]\|^2$ on four copies of a compact simple Lie algebra. We prove by induction on its dimension $d$ that the integral of $e^{-tF}$ on the unit ball is $O((1+t)^{-d})$ for $d>3$, and $O((1+t)^{-3}\log(e+t))$ for $d=3$. On the closed shell $1/2\le |X|\le1$ each zero has $q>0$ because the ambient center vanishes. Cover the zero set by finitely many charts of (15). Off them the integrand is exponentially small at large $t$. In a chart the Gaussian part costs $(1+t)^{-3q/2}$. The $4s$ central variables range over a bounded set. The smaller simple factors of $\mathfrak k$ give by induction a bound
$$
 C(1+t)^{-(d-q-s)}\log(e+t)^m
$$
with $m$ the number of three-dimensional simple factors, since the derived algebra is an orthogonal sum of simple ideals. For $d=3$ the proper nonzero commuting centralizer is one-dimensional, and the shell bound is $O((1+t)^{-3})$. For $d>3$ the strict inequality $q/2>s$ makes the shell bound $O((1+t)^{-d-\delta})$ for some $\delta>0$, absorbing all logs. Sum shells of radii $R=2^{-j}$ with volume factor $R^{4d}$ and parameter $tR^4$. The terms with $tR^4\le1$ have sum $O(t^{-d})$ at $t\ge1$. Above the split the strict case gives a geometric sum, and the borderline case costs a logarithm. This closes the induction. Rescaling the ball by $t^{1/4}$ proves finiteness of $I_G=\int_{\mathfrak g^4}e^{-F(X)}dX$ for $d>3$.

For $J_1$ with $d>3$, the same compact chart argument away from central tuples gives $o(t^{-d})$. In fixed small neighborhoods of central tuples use (15) with $q=0$ and the just-proved homogeneous bound. A ball of radius $t^{-1/4}$ there gives a matching lower bound. Thus $J_1(t)\asymp(1+t)^{-d}$. Together with (14) this proves (11). For dimension three the extra logarithm cannot be dropped by this argument. The normalized SU(2) estimates in [issue 6454](https://github.com/OpenRSI-Foundation/physics-commons/issues/6454) treat that case separately.

For SU(3) and $c\ne1$, choose a direction $i$ with nontrivial twist. Up to reversing the central exponent the temporal and $i$th holonomies obey $UV=\omega VU$ with $\omega=e^{2\pi i/3}$. The matrix $V$ cycles the eigenvalues of $U$, hence they are three distinct phases forming an orbit of $\omega$. Determinant one forces the set $\{1,\omega,\omega^2\}$. In this basis $V$ is a cyclic shift with product of weights one, so phases of basis vectors reduce it to the plain shift. The unitary change of basis can be multiplied by a scalar to have determinant one. The pair has only scalar commutant. Each remaining spatial holonomy must be a prescribed power of $V$ times a central element, since it commutes with $V$ and has the prescribed commutator with $U$. This also constructs zeros for each twist. Thus $q=8$ at every zero. The normal Gaussian in (15) gives $J_c(t)\asymp(1+t)^{-12}$ by compactness and the lower estimate in one chart. Substitution in (14) proves (12), and finite Fourier inversion gives (13).

Only the finite-size Wilson action was used. No statement at $v=o(\log b)$ is assumed to be in the physical scaling window of YM-D15.
