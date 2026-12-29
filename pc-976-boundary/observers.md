# Normal observers and the limiting data

Companion to [the index prescription](proof.md). Here the full second fundamental forms are controlled, which also permits the residual test (5). In [the selection theorem](selection.md) we use only the two traces and the normal connection, so the limiting data and the flat-space options differ. The reference weight below illustrates what happens when both shears are retained.

## Question and result

Fix time orientation, outside, oriented surface, compatible spin structure and the geometry needed in (1) and (5) of the paper. Can the scalar readings be made independent of the smooth normal pair used to record these data? Can one always do this by a continuous finite choice of the normal observer?

There are different answers to the two questions. We give a geometric rule for continuous, boost-independent **data**, valid without sign conditions on either expansion. Generically it is realized by the unique normal observer minimizing a strictly convex strain functional. In the one-sided case the data belong to the closure of the boost orbit and the infimum is not attained. A finite equivariant observer on the entire domain is impossible. The spectral conclusions for scalar quantities use the index and sign theorems of the paper, while the observer theorem itself is independent of spinors. The construction fixes no universal spatial axes and the physical optimality of the particular functional is not asserted.

## O1. Geometry and objective

Work component by component. Here $R=\sqrt{|S_i|/(4\pi)}$ is the area radius of the component only for the observer calculation. Continue to use the paper's total area radius for the final direct-sum spectrum and normalization. Write $g$ for the surface metric, $\gamma=R^{-2}g$, and use the dimensionless self-adjoint endomorphisms
$$
 X=R g^{-1}(h+K_T),\qquad Y=R g^{-1}(h-K_T),\qquad
 x=\tfrac12\operatorname{tr}X=RA/2,\qquad y=\tfrac12\operatorname{tr}Y=RB/2.
$$
The two second forms are those of the outward unit spacelike normal $s$ and the future normal $n$. Set $X_0=X-xI,\ Y_0=Y-yI$. Norms of endomorphisms are Hilbert–Schmidt. Put $Z=\langle\nabla n,s\rangle$ on tangent directions. A smooth boost $f$ gives
$$
 (X_f,Y_f,Z_f)=(e^f X,e^{-f}Y,Z+df),\qquad
 n_f=\cosh(f)n+\sinh(f)s.
$$
In particular $p=xy$ is invariant. The dimensionless deviation $1-p$ vanishes on round Minkowski cuts. Its area average is $2m_H/R$ in the convention $m_H=R(1-\int AB\,dS/(16\pi))/2$ on a sphere. Use the following smooth invariant weight, evaluated on the untransformed data once:
$$
 w=\frac{(1-p)^2}{1+(1-p)^2+y^2|X_0|^2+x^2|Y_0|^2}.                 \tag{O1}
$$
It is strictly positive when either trace is zero. It controls arbitrarily large shear near round infinity because $w |Y_0|^2\le(1-p)^2/x^2$ whenever $x\ne0$, with the symmetric bound for $X_0$. It is dimensionless, symmetric under exchange of the null forms and independent of the answer sought. This is one design choice. [The radiation and ambiguity tests](examples.md) explain the need for care with the shear term and exhibit another admissible weight.

Minimize over the rapidity $f$ the following measure of the spatial variation of $n_f$:
$$
 \mathcal E(f)=\int\left[|Z+df|_\gamma^2+\tfrac12(x e^f-y e^{-f})^2
          +\tfrac{w}{4}|e^f X_0-e^{-f}Y_0|^2\right]dV_\gamma .          \tag{O2}
$$
The first term measures the change of the normal within the normal plane. The middle term is the squared trace part of the tangential gradient of $n_f$, measuring area expansion. The last is its squared shear with weight $w$. At $w=1$ this is the integral of the full squared ambient derivative of the normal, positive since $\nabla_a n_f$ lies in the positive-definite space perpendicular to $n_f$. No minimization of the mass itself is assumed.

Discarding terms independent of $f$ leaves
$$
 \int(|Z+df|^2+a e^{2f}+b e^{-2f})\,dV_\gamma,\qquad
 a=x^2/2+w|X_0|^2/4,\qquad b=y^2/2+w|Y_0|^2/4 .                       \tag{O3}
$$
The coefficients are nonnegative. Pointwise $a=0$ exactly when $X=0$ and $b=0$ exactly when $Y=0$, including trace-free data, by the positivity of $w$ at $p=0$. If the input is boosted by $u$, then $\mathcal E_{\rm new}(f)=\mathcal E_{\rm old}(u+f)$.

## O2. Explicit reduction and the regular case

Use $\Delta=\operatorname{div}\nabla$ so the spectrum is nonpositive. Solve $\Delta h_0=-\operatorname{div}Z$ with mean zero and apply this boost first. The resulting $Z_c$ is co-closed. This fixes the nonconstant part of a preliminary frame. The coefficients in what follows are recalculated there. For a different starting boost $u$ the change in $h_0$ is $-u+\langle u\rangle$. Thus only a constant boost remains.

Suppose both $\int a$ and $\int b$ are positive. Add the constant $c=\tfrac14\log(\int b/\int a)$. The resulting tensors $X_c,Y_c$ and coefficients $a_c,b_c$ are independent of the starting boost. Both integrals are now equal. There is no condition on their supports overlapping. In this balanced frame the remaining equation is
$$
 \Delta v=a_c e^{2v}-b_c e^{-2v}.                                     \tag{O4}
$$
It has a unique smooth solution. Indeed solve $\Delta u=a_c-b_c$ with mean zero and let $M=\|u\|_\infty$. Then $u-M$ is a subsolution and $u+M$ a supersolution of $-\Delta v+a_c e^{2v}-b_c e^{-2v}=0$. On this interval choose $L>0$ larger than the derivative in $v$ of the nonlinear term. Starting at the lower barrier iterate $(-\Delta+L)^{-1}(Lv-a_c e^{2v}+b_c e^{-2v})$. The maximum principle makes the iterates increasing and bounded above by the upper barrier. Uniform elliptic estimates give compactness in $C^1$ and bootstrapping gives a smooth solution. Hence
$$
 \|v\|_\infty\le 2\|\Delta^{-1}(a_c-b_c)\|_\infty.                     \tag{O5}
$$
Here the inverse acts on zero-mean functions. The second variation along a real test $\phi$ is
$$
 2\int (|d\phi|^2+2(a_c e^{2v}+b_c e^{-2v})\phi^2)\,dV_\gamma.
$$
It is strictly positive on nonzero variations. This proves global minimality and uniqueness, also by convexity against any finite-energy Sobolev competitor. The linearized operator is invertible by this same positivity and compact ellipticity, giving smooth dependence in the regular region. The selected triple is $(e^vX_c,e^{-v}Y_c,Z_c+dv)$. The total rapidity relative to the original pair is $h_0+c+v$.

## O3. Null degeneracies and continuity

If $X$ or $Y$ is identically zero on the component, use the reduced triple
$$
                 (0,0,Z_c).                                           \tag{O6}
$$
When both vanish the minimum occurs for all constant boosts of the co-closed frame. When exactly one vanishes, integrating (O4) forbids a finite critical point. In the co-closed frame a constant boost sending the remaining tensor to zero attains the infimum in the limit, since $\int|Z_c+df|^2=\int|Z_c|^2+\int|df|^2$. This is a specified limiting rule. It makes no assertion that every minimizing sequence converges smoothly or that the limiting tensors have a separate spacetime filling.

Here is the key uniformity issue. Take any smoothly convergent sequence of surface data, after the usual local identifications of the underlying compact manifolds, whose limit is degenerate. The first Poisson solve varies smoothly. Suppose for example $X\to0$ in this co-closed frame. Then $p\to0$ uniformly and $w$ is uniformly bounded below by a positive number. Thus $\int a\asymp\|X\|_2^2$ and $\int b\asymp\|Y\|_2^2$ with uniform constants. For regular members of the sequence,
$$
 \|e^c X\|_{C^k}\le C\,\|Y\|_2^{1/2}\|X\|_2^{-1/2}\|X\|_{C^k},\qquad
 \|e^{-c}Y\|_{C^k}\le C\,\|X\|_2^{1/2}\|Y\|_2^{-1/2}\|Y\|_{C^k}.
$$
For fixed $k$ use Sobolev embedding and interpolation
$$
 \|T\|_{C^k}\le C\|T\|_2^{1-(k+2)/m}\|T\|_{H^m}^{(k+2)/m},
 \qquad m>2(k+2).
$$
The exponent of the low norm exceeds $1/2$. Both products tend to zero even when both tensors vanish at very different rates or are spatially concentrated. The same estimates hold if $Y\to0$ instead. Now $a_c,b_c\to0$ smoothly, (O5) gives $v\to0$ uniformly, and (O4) followed by elliptic estimates gives smooth convergence to zero. Degenerate members already satisfy (O6). This proves continuity for arbitrary smooth paths and sequences, without analyticity or an assumption on orders of vanishing.

Any continuous boost-invariant scalar on the surface data, whenever defined also at the limiting triple, must give a one-sided triple the same value as (O6) by taking constant boosts to infinity in the appropriate direction. The extension is forced once the regular rule is chosen. This observation concerns values on the data space. No existence of a separate filling for every limit is required.

## O4. Why no continuous finite observer can cover the same data

In the surface-data formulation let a finite rapidity selector satisfy $f(D^u)=f(D)-u$. At $X=Y=0$, constant boosts stabilize the input data, making this equation impossible. Even deleting the doubly zero data does not suffice. On a unit round sphere take $X=xI,\ Y=yI,\ Z=0$ with $0\le x,y\le1$. For $\epsilon>0$ the data $(1,\epsilon)$ and $(\epsilon,1)$ are related by $u=\log\epsilon$. Their limiting data are both nonzero as pairs. The difference of the selected rapidities would have to diverge, in contradiction with continuity at both limits.

These data are compatible with the strict dominant energy condition. Near either endpoint set $H_0=(x+y)/2$, $k=(x-y)/2$, $C=1-H_0^2>0$. Use a ball in the three-sphere of curvature $C$ with polar angle $\arccos H_0$. Its boundary radius is one and its outward principal curvature is $H_0$. In the spacetime $-dt^2+e^{2kt}g_C$ the slice at zero has $K=kg_C$ and $Z=0$. Its energy density and pressure in units of $8\pi$ are $3(k^2+C e^{-2kt})$ and $-3k^2-C e^{-2kt}$. They give strict dominance. This includes the doubly marginal hemisphere. The obstruction concerns rules based on these boundary data alone, with no distinguished ambient observer or preferred filling supplied.

On these round data with $x,y>0$, $f=\tfrac12\log(y/x)$ and the signed scalar mass is $1-\sqrt{xy}$. At either axis the limiting mass is one. The old fixed-frame values $1/2$ and $(\sqrt{73}-5)/8$ from [the preceding comparison](background.md) now both give $1/2$ for the signed rule. On an ordinary outward sphere the residual bound is inactive since these are the levels closest to zero. The Misner–Sharp mass in that example is still $3/8$. Removing the boost dependence does not restore every spherical normalization.

## O5. Substitution, signs and frames

For each component return to dimensional units using $g^{-1}h=(X_*+Y_*)/(2R)$ and $g^{-1}K_T=(X_*-Y_*)/(2R)$ with the selected triple $X_*,Y_*,Z_*$. Substitute these data once in the full operator and the tangential derivative of §2. Use the signed readings (3)–(4), or use the upper bound (5) consistently on all surfaces for the unrestricted Minkowski test. No test of whether a filling is flat enters either evaluation.

On regular data this is an actual smooth observer and all sign conclusions of the paper follow. In (O6) approximate with constant boosts in the co-closed frame. For each finite boost these are actual data of the same region. The coefficients converge smoothly, although the observers themselves need not converge. At fixed metric, changes of the surface operator are bounded multiplication tending to zero. The ordered signed levels are continuous by common-gap transport, including across a tie. For the residual frequencies $d_j$ the first-order tangential derivatives differ by a bounded term of norm tending to zero, so the min–max formula for their norms gives the same continuity. For varying smooth metrics the common-gap proof in §3 applies, and the residual operators in a common bundle converge from $H^1$ to $L^2$. Equivalence of their graph norms to $H^1$ locally uniformly gives convergence of the min–max values in both directions.

It follows that the mass is nonnegative for dominant-energy fillings and the corresponding flat assertions of §§4–5 hold. The proof passes **non-strict** inequalities through (O6). Strict positivity for the signed version where dominance is strict somewhere follows as before in the region with a finite minimizer. No unconditional strict claim is made about the one-sided limit. Equation (5) retains the counterexample from the reversed round flat collar. There $x=y=-1$ in unit-radius variables, the preferred boost is zero and the upper bound gives zero even with positive curvature in the interior.

The selected tensors and hence the ordered readings are unchanged by every smooth boost used to record the input. This fixes energy, momentum magnitude and mass. For vector components use the same calibrated axes and the same rule at spectral ties as in §5 of the paper, applied **after** reduction. In particular, spectral data alone do not pick axes in unrelated laboratories. A change of the external spin frame of a finished matrix by $G\in SL(2,\mathbb C)$ acts by congruence and preserves the determinant. The construction introduces no unique preferred physical frame among all conceivable choices of functional.

The spherical and toroidal examples of §7 require no sign assumption. On the torus at the crossing, $X=0$ and $Y$ is not zero. In the product frame $Z=0$ and (O6) gives the intrinsic torus Dirac operator. The antiperiodic meridian provides the gap $1/(2p_{\rm mer})$, where $2\pi p_{\rm mer}$ is its length. Both selected levels equal this value. Both formulations remain defined on the perturbed surfaces, even when the expansion has both signs. On the deformed equatorial sphere at time symmetry, $X=Y$, $Z=0$ and $f=0$ minimizes the objective, including when both traces change sign. At the exact equator the two tensors vanish and the value is the one in the paper.

## O6. The two asymptotic limits

Here the component is the large sphere. Use precisely the hypotheses and unboosted Cartesian identifications at the two ends in §6 of the paper. With $\varepsilon=1/r$ they give
$$
 \|\gamma-\omega\|_{C^1} +\|x-1\|_\infty+\|y-1\|_\infty+\|Z\|_\infty=O(\varepsilon).
$$
The desired estimate must allow the incoming trace-free second form to be large. From (O1),
$$
 w(|X_0|^2+|Y_0|^2)\le (1-xy)^2(y^{-2}+x^{-2})=O(\varepsilon^2).
$$
Therefore $a,b=1/2+O(\varepsilon)$ uniformly. The mean-zero first solve for $h_0$ has $W^{1,q}$ norm $O(\varepsilon)$ for fixed $q>2$, using the divergence-form estimate on the unit sphere, stable by small perturbation of the metric. For clarity one may write the equation with the round measure as an equation for $\Delta_\omega h_0$ with an added divergence of $O(\varepsilon)dh_0$, and absorb this term in the round gradient estimate. The constant part follows from the mean condition. Thus $\|h_0\|_\infty=O(\varepsilon)$ by Sobolev embedding. The balancing constant is $O(\varepsilon)$ and $a_c,b_c=1/2+O(\varepsilon)$. Equations (O5) and (O4) give $v=O(\varepsilon)$ in $W^{2,q}$ by the zero-mean estimate and the bound on its mean. The physical choice differs from the indicated asymptotic frame by $f=O(\varepsilon)$ in $W^{1,q}$. In particular no bound on an angular derivative of the shear is needed.

The boosted normalized operator still differs from the round model by $O(\varepsilon):H^1\to L^2$. For the new connection term use $H^1\subset L^{2q/(q-2)}$ on a compact two-surface and Hölder with $df\in L^q$. As in §6 of the paper the nearby rank-two cluster contains the indexed pair. Equation (5) is inactive because the two levels are the two nearest zero in absolute value. Let $U$ denote the unboosted asymptotic trial pair of §6 and $G_f=\operatorname{diag}(e^{-f/2},e^{f/2})$. The pair $G_f U$ still differs by $O(\varepsilon)$ in $H^1$ from the round pair. The exact identity
$$
 \int_S (G_f U)^\dagger F_f(G_f U)\,dS=\int_S U^\dagger F U\,dS
$$
holds before orthonormalization. Equation (6) of the paper applied twice therefore changes the matrix only by $O(R\varepsilon^2)=O(1/r)$. This includes all components of both asymptotic four-vectors. Using the same limiting Cartesian pair instead of $G_fU$ changes the projected orthonormal frame by $O(\varepsilon)$ and gives the same limit. The argument also preserves the small spatial sphere expansion of §6 with $\varepsilon=r^2$ when $K$ vanishes at the center.

There is a useful broader sufficient condition. A nonnegative smooth invariant shear weight with positive value wherever $xy=0$, locally bounded on smooth data and $w(|X_0|^2+|Y_0|^2)=O(\varepsilon)$ on the ends suffices for these conclusions. The specific choice (O1) has a stronger quadratic estimate. It is not uniquely selected by the asymptotic conditions.

## O7. Loss of differentiability

On the smooth spherical family of §O4 with $x=1$ and $y=t>0$ small, the reduced mass is $1-\sqrt t$. The limiting mass is one, with quotient of increments $-1/\sqrt t$ from the positive side. This gives a strict-energy example where even local Lipschitz regularity of the resulting mass in the original surface data fails. Continuity across the one-sided strata is the assertion. Smooth transport of an observer across those strata or a general differentiable flux law is not obtained.
