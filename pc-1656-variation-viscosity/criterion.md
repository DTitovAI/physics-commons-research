# A finite spectral test for constant coefficients

## Statement

Let $A$ be real strictly hyperbolic, $B=B^T>0$ and suppose $H=H^T>0$ symmetrizes $A$ with $HB+B^TH\ge0$. For $M(k)=-ikA-k^2B$ there is a finite list of real contact frequencies and analytic blocks of the form
$$
 M_{\rm block}(k_*+h)=i\sum_{j=0}^{n-1}a_j h^j I+h^n N(h),\qquad
 n\ge2\ \text{even},\quad \max\Re\sigma(N(0))<0. \tag{1}
$$
Only branches with purely imaginary value at $k_*$ enter this list. A block separated strictly to the left is discarded. For each retained block let $p$ be the first $2\le j<n$ with $a_j\ne0$. Assign weight $\beta=(n-p)/(2n)$ to it and weight zero if no such $p$ exists. Write $\beta_*$ for the largest weight.

For $G_T=\mathcal F^{-1}e^{TM}$, there are positive constants depending on the matrices with
$$
 c(1+T)^{\beta_*}\le \|G_T\|_{L^1}\le C(1+T)^{\beta_*}. \tag{2}
$$
One may integrate any fixed matrix norm. In particular the viscosity family is uniformly BV bounded on the line precisely when **all weights vanish**. If $\beta_*>0$, some one fixed compactly supported real step datum, of arbitrarily small variation, gives this order of variation at $t=1$ as $\epsilon\downarrow0$. The result does not require simple eigenvalues at nonzero contacts.

Independently of the weights, solutions from BV data converge locally in $L^1$ to the characteristic translations for fixed time. For $L^2$ data, pointwise Fourier convergence and entropy contraction yield strong $L^2$ convergence directly. For general BV data one can truncate away from any chosen compact interval and time horizon. To see locality explicitly, cut off outside $[-D,D]$ and use the [physical energy estimate](proof.md) of Section 5 with weight $e^{-x/\epsilon}$ for the right tail, $e^{x/\epsilon}$ for the left. A bounded right tail initially supported on $[D,\infty)$ has weighted squared norm $\le C\epsilon e^{-2D/\epsilon}$ and its squared norm on $[-R,R]$ by time $t$ is $\le C\epsilon e^{(Ct+2R-2D)/\epsilon}$. The estimate holds by compact truncation and then passage to the limit for each fixed viscosity by integrability of its kernel. Choose $D$ large enough also for the inviscid speeds. This proves the asserted local convergence.

## Construction of the list

Conjugate by $H^{1/2}$. For real $k$ the Hermitian part of $M$ is nonpositive. At large $|k|$ physical ellipticity places the whole spectrum strictly to the left. Contacts can occur only at the zeros of the polynomial
$$
 \operatorname{Res}_z\{\det(zI-M(k)),\det(zI+M(k)^*)\},
$$
where the adjoint is extended from real $k$ by conjugating coefficients only and transposing. It is not the zero polynomial by the high-frequency separation. Conversely at real $k$ any common eigenvalue is imaginary by dissipativity. This proves finiteness.

Near a contact use the analytic spectral subspaces of the distinct eigenvalues at the center. These can be constructed by contour integrals of the resolvent with circles separating the eigenvalues. Project fixed bases and orthonormalize **within each subspace** by real-analytic Gram–Schmidt. Concatenation gives an analytic invertible matrix near the center, with uniformly bounded inverse. The invariant subspaces need not be mutually orthogonal. Restriction in each individual orthonormal frame preserves dissipativity. An imaginary eigenvalue is semisimple since the exponential at that frequency is contractive. Its whole restricted matrix at the center therefore equals $ia_0 I$.

Subtract that imaginary scalar and divide by $h$. More generally after removing the first $j$ scalar coefficients and factoring $h^j$, the analytic matrix left over has nonpositive Hermitian part for $h>0$, and for $h<0$ the same inequality if $j$ is even or the reverse if $j$ is odd. Thus at zero the odd steps are skew-Hermitian, the even steps dissipative. At an even step collect any strictly stable eigenvalues, including possible Jordan blocks, as a single group away from the imaginary axis. This yields (1) for that group. Split the remaining imaginary eigenvalues as before, subtract their scalar values and proceed. Multiplication by $h$ and the removed scalars commute with all restrictions. If the process failed to terminate, a nested branch could drop dimension only finitely often. Once the dimension is constant all subsequent Taylor coefficients on this block would be scalar imaginary. For this argument keep the existing frame whenever no split is needed. Convergence of the series would give an interval of contacts, already excluded. This proves (1) by finite recursion.

## Estimate

Around each contact use a cutoff equal to one on a smaller neighborhood, with disjoint supports. All analytic transformations and their inverses have bounded first derivatives there. The complementary frequencies have exponentially small inverse-transform $L^1$ norms for $T\ge1$ by the argument in [Section 3](proof.md). This applies also to noncontact blocks on the cutoffs.

Remove the scalar constant and linear phase from (1). On a small closed interval of $h$, there is a fixed resolvent contour for $N(h)$ strictly in the left half-plane. Hence $e^{Th^nN(h)}$ has norm $\le C e^{-cTh^n}$ and derivative bounded by $CT(|h|^{n-1}+|h|^n)e^{-cTh^n}$, allowing a smaller $c$. Include cutoff and frame factors. Scaling $h=T^{-1/n}y$, the resulting multiplier has $L^2(dy)$ norm $O(1)$ and derivative norm $O(1+T^{1-p/n})$, with the growing term omitted in the absence of $p$. The derivative of the scalar phase obeys this estimate after multiplication by the decaying factor. Inequality (1) of the main proof gives $O(T^\beta)$ for its inverse-transform $L^1$ norm. Dilation and modulation leave that norm invariant. The short-time estimate follows from physical ellipticity. The lower bound of order one follows from $M(0)=0$.

For a block of positive maximal weight choose a real coordinate vector $e$ whose projection in its analytic coordinates is nonzero at $h=0$. Such a vector exists since real coordinate vectors span the complexification. Apply the block rows of the inverse frame and a smooth filter $\chi(T^{1/n}h)$ supported at $1<T^{1/n}h<2$ to the output. This family is bounded on $L^1$ by (1) of the main proof in the rescaled variable. With $y=T^{1/n}h$ the resulting inverse transform for a single jump has a scalar oscillatory phase and vector amplitude converging in $C^1$ to
$$
 \chi(y)e^{y^n N(0)}v,\qquad v\ne0.
$$
It has nonzero limiting $L^2$ norm. The phase curvature has absolute value bounded below by $cT^{1-p/n}$ throughout this band because the leading nonlinear monomial dominates. Van der Corput gives $L^\infty=O(T^{-\beta_*})$ and thus $L^1\gtrsim T^{\beta_*}$. For the derivative of the evolution of $e{\bf1}_{[0,1]}$ at $t=1$, the transformed amplitude is multiplied by $1-e^{-iTk_*}e^{-iT^{1-1/n}y}$. As in the main proof the two translations preserve the upper bound on the supremum and the cross term tends to zero in the squared $L^2$ norm. The lower bound follows for this fixed initial condition. The upper bound for BV is convolution against the derivative measure. This proves (2) and the criterion.

## A sharp dichotomy for two fields

Use characteristic coordinates orthonormal for $H$ and write the transformed diffusion as $C$. Its symmetric part is nonnegative, and its eigenvalues are positive. If both diagonal entries are positive, the only contact is zero. Indeed a nonzero imaginary-axis eigenvector must lie in the complexified real kernel of $\operatorname{sym} C$. That kernel is at most one-dimensional, so after multiplication by a phase the vector is real. The real part of the eigenvalue equation would give $Cv=0$, impossible. The second-order dissipative coefficients at zero are the two positive diagonal entries, so variation is uniformly bounded.

If one diagonal entry is zero, after relabeling and subtracting the first speed the symbols have
$$
 D=\operatorname{diag}(0,a),\qquad
 C=\begin{pmatrix}0&-b\\ b&c\end{pmatrix},\qquad ab\ne0,\ c>0.
$$
Indeed positivity of the symmetric part forces the off-diagonals to cancel, the determinant rules out $b=0$ and the trace gives $c>0$. The slow eigenvalue is $i(b^2/a)k^3-(b^2c/a^2)k^4+O(k^5)$, the other has quadratic damping. There are again no nonzero contacts by the same kernel argument. The exponent is exactly $1/8$ in every such case. This exhausts the two-field class.

