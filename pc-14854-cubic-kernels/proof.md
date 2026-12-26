# A cubic factor suffices for closure of the O(4) series product

**Theorem.** In [PC-14854](https://openrsi.foundation/openrsi-physics/commons/p/PC-014854/), if either factor is a polynomial of degree at most three, the series product belongs to $\mathcal K$. The other factor can be any member of $\mathcal K$, including an infinite product. We use only the product class in the question. In particular neither factor needs a primitive in that class.

[Tomar, Sections 4.3–4.6](https://hexagonmath.org/pdf/2611.01234v1) proves closure when one input is a derivative of a member of the class (Lemma 4.9, L2) and singles out two cubics outside this subclass as the first open case (Remark 4.12). We use L2 on special families. We leave the unrestricted Conjecture 4.11 open.

## 1. The operator and strictness in an open family

Write $u=a\cdot x$, $v=b\cdot x$, $t=a\cdot b$ for unit $a,b$ and uniform $x$ on $S^3$. For a fixed second factor $B$, let $T$ be integration of a polynomial of $u$ against $B(v)$ divided by $\int B(v)\,d\omega(x)>0$. Use $\mathbb E_B$ for this probability law. Put
$$
 p=\mathbb E_B v,\quad q=\mathbb E_B v^2,\quad
 s=(4q-1)/3,\quad r=\mathbb E_B(2v^3-v).
$$
Conditionally on $v$, the remaining direction is uniform on $S^2$, with coordinate variance $1/3$ and zero odd moments. Thus
$$
 T1=1,\quad Tu=pt,\quad Tu^2=st^2+(1-s)/4,\quad
 Tu^3=rt^3+(p-r)t/2.
 \tag{1}
$$
Equivalently $T$ has multipliers $1,p,s,r$ in the basis of Chebyshev polynomials of the second kind through degree three. The unweighted density of $v$ is $(2/\pi)\sqrt{1-v^2}$.

Initially take $B$ monic of fixed degree $N\ge3$ with distinct roots strictly below $-1$. Then $p,s,r>0$. Indeed $B$ has strictly positive monomial coefficients, and the recursion $2v U_k=U_{k+1}+U_{k-1}$ with $U_{-1}=0$ gives strictly positive coefficients in the $U_k$ basis through degree $N$. Orthogonality for the displayed density gives the signs. Multiplying $B$ by a positive constant is immaterial.

We use the following strictness observation. If a monic cubic $P$ with nonzero coefficients in all four $U_k$ modes has a primitive in $\mathcal K$, then $TP$ has three **simple** real roots. Indeed, omit the normalization. Perturbing $B$ by small multiples of $U_0,\ldots,U_3$ preserves its degree, positive leading coefficient and the strict root condition. It realizes a full open neighborhood of output coefficients by (1) and orthogonality. Every output there has only real roots by L2. A polynomial with a multiple real root cannot be an interior point of that set, since a repeated real pair can be moved off the line. All cubics used here have the requisite modes by their positive monomial coefficients.

In particular the observation applies to $(u+a)^3$ and $(u+1)^2(u+b)$ for $a,b\ge1$. For the latter take the primitive
$$
 (u+1)^3\big((u+1)/4+(b-1)/3\big).
$$

## 2. Strict signs after deleting from a quadratic

We first prove
$$
 (3+s)p^2>4s,\qquad\text{equivalently}\qquad (2+q)p^2>4q-1. \tag{2}
$$
Choose the exponential tilt $e^{zv}$ of the same unweighted density with mean $p$. The mean $m(z)$ increases strictly from zero to one on the positive half-line by its positive variance derivative and concentration at one. The ratio of the normalized $B$ density to the tilt is log-concave, since $\log B$ is concave. Thus the difference of the two densities is positive on an interval, negative outside, up to zeros. Equal mass and first moment force both crossings unless the laws coincide (a single sign change contradicts equality of first moments after subtracting the crossing point). Integrating the difference against the monic quadratic with those crossings as roots shows that $q$ is at most the second moment of the tilt.

For the tilt, integration of the derivative of $(1-v^2)^{3/2}e^{zv}$ yields that second moment as $1-3m/z$. Consequently $m'=1-m^2-3m/z$. The proposed inequality is hardest at the largest second moment. There it is equivalent to
$$
 z<f(m),\qquad f(m)=m+\frac{3m}{1-m^2}.
$$
At zero the semicircle moments $1/4,1/8$ of orders two and four give $m=z/4-z^3/96+O(z^5)$, so $f(m)-z=z^3/192+O(z^5)$. At any positive equality point,
$$
 f'(m)m'=\frac{4+m^2+m^4}{4-m^2}>1,
$$
ruling out a first contact from above. This proves (2).

For $a,b\ge1$ the quadratic output
$$
 Q=T((u+a)(u+b))=st^2+(a+b)pt+ab+(1-s)/4
$$
satisfies
$$
 Q(-a/p)=-a^2(1-s/p^2)+(1-s)/4<0
$$
by (2), since $s<1$. The same holds at $-b/p$. Both deletion linears $pt+a,pt+b$ therefore vanish strictly between its two simple roots. **At either root of $Q$ these linears have the same nonzero sign.**

## 3. No loss through infinity

The homogeneous multiplier $1,p,s,r$ sends any cubic $\prod_{i=1}^3(t+c_i)$ with $c_i>0$ to a simple real-rooted cubic, multiplying each monomial coefficient by the multiplier of its degree. To see this first scale $(u+M)^3$ by evaluating its output at $Mt$ and dividing by $M^3$. The limit
$$
 1+3pt+3st^2+rt^3=\prod_{\ell=1}^3(1+d_\ell t)
$$
has only negative real roots by Section 1 and closure under limits. They are simple by the same open perturbation of $B$ applied to the unnormalized limiting coefficients, which are independent linear functionals of $B$. In particular $d_\ell>0$ are distinct, $p^2>s$ and $s^2>pr$ by the strict elementary symmetric mean inequalities.

For completeness, the general homogeneous image is the average of $\prod_i(c_i+d_{\pi(i)}t)$ over the six permutations. For $\operatorname{Im}t>0$, the polynomial $P(z)=\prod_\ell(z+d_\ell t)$ has all zeros strictly in the lower half-plane. Replace one of its $k$ still equal arguments $z$ by $c_i$ in the symmetric multiaffine polarization. On the diagonal this operation sends $P$ to $P+(c_i-z)P'/k$. All remaining zeros stay strictly below the real line. Indeed $w^kP(c_i+1/w)$ has all its zeros strictly above the line, differentiation keeps them there by Gauss–Lucas, and reversing the transformation gives exactly this operation up to a nonzero factor. The degree falls by one since $P'(c_i)\ne0$ when $k>1$. Repetition gives the nonzero average, proving real-rootedness by conjugation. Again openness of the four unnormalized multipliers makes the roots simple.

Let $1\le a\le b\le c$ vary, and assume $B$ ranges in a compact subset of the strict family of Section 1. With $c\to\infty$ the cubic
$$
 F= T((u+a)(u+b)(u+c))
 = rt^3+s(a+b+c)t^2+
 \left(p(ab+ac+bc)+(p-r)/2\right)t+
 abc+(1-s)(a+b+c)/4 \tag{3}
$$
has three distinct real roots eventually, uniformly. Otherwise pass to a bad subsequence with $B$ convergent, $a/b\to\eta$, $b/c\to\xi$, and $b$ converging in the extended half-line. Use limiting multipliers in what follows.

* If $b$ stays bounded, $F(t)/c$ tends to a quadratic from Section 2, after a further subsequence.
* If $\xi>0$ and $\eta>0$, $F(cz)/c^3$ tends to the homogeneous image with shifts $\eta\xi,\xi,1$.
* If $\xi>0$ and $\eta=0$, the same scaling gives $z(rz^2+s(1+\xi)z+p\xi)$, with three simple real roots by $s^2>pr$.
* If $b\to\infty$ and $\xi=0$, then $F(bz)/(b^2c)$ tends to $sz^2+p(1+\eta)z+\eta$, with two simple real roots by $p^2>s$, including $\eta=0$.

In every case two disjoint sign changes persist. A cubic with two sign-changing distinct roots has three simple real roots here, since the two odd multiplicities must be one and the remaining root is real and distinct. This proves the uniform assertion.

## 4. First contact at finite shifts

Join the target $B$ to a starting $B_0$ by moving ordered roots along straight segments. Take $B_0$ proportional to the derivative of $\prod_{\ell=2}^{N+2}(v+\ell)$. All along the path the roots are distinct and strictly below $-1$. Near $B_0$ all monic polynomials still have a primitive with simple roots strictly below $-1$, by continuity using the same integration constant in the monic normalization. Thus at $B_0$ every cubic input of the required form has simple real output by L2 and the open perturbation argument (now applied to $B$ in this neighborhood).

If simplicity and reality ever fail, Section 3 and compactness give a first path parameter of failure for some finite shifts. Indeed outside a common bounded set all cubics are good, and on a compact set failure is closed. At contact **every** shift choice still has all roots real by passage from earlier times. Fix a multiple root $x$ for one choice. Sections 1 and 2 already handle three equal shifts and any two shifts equal to one. Hence at least two shifts are interior, strictly bigger than one.

Deleting an interior factor gives a quadratic $Q_i$. Moving the corresponding shift in either direction gives $F+\epsilon Q_i$. Necessarily $Q_i(x)=0$. For a double root, a nonzero value would destroy the real pair for one sign of $\epsilon$, as seen by scaling $t=x+\sqrt{|\epsilon|}z$. At a triple root use $t=x+|\epsilon|^{1/3}z$ instead. Even with $Q_i(x)=0$ a triple root is impossible, since $Q_i'(x)\ne0$ by Section 2 and, after dividing out $t-x$, one sign destroys the remaining real pair. So $F''(x)\ne0$.

Two distinct interior shifts are impossible. Their deletion quadratics differ by a nonzero multiple of the remaining linear output, which cannot vanish at a deletion root by Section 2. Thus the only possibility left, up to order, is $(a,a,1)$ with $a>1$. Put $Q=T((u+a)(u+1))$, so $Q(x)=0$.

* Splitting the two equal shifts to $a+\epsilon,a-\epsilon$ gives $F-\epsilon^2(pt+1)$. Reality forces $(px+1)/F''(x)\ge0$.
* Increasing the unit shift to $1+\epsilon$ gives $F+\epsilon T((u+a)^2)$. At $x$ the added coefficient is $(a-1)(px+a)$ by subtracting $Q$. Reality forces $(px+a)/F''(x)\le0$.

Both tests follow from the quadratic scaling at the double root. Their signs contradict Section 2. This eliminates the first failure.

## 5. Endpoints, limits and scope

For any polynomial $B$ in the class, approximate it by polynomials of degree at least three with distinct roots strictly below $-1$, splitting repeated roots, moving endpoint roots out and adding factors $1+v/R$ with distinct large $R$ if necessary. The same polynomial approximation works for entire $B$ by truncating its product and replacing the exponential by $(1+\sigma v/k)^k$ for sufficiently large $k$, then perturbing as above. These approximations converge uniformly on $[-1,1]$. Hence (1) gives coefficient convergence, and the output is nonzero since the integral is strictly positive throughout $[-1,1]$. A nonreal root would persist under small perturbations. All finite roots are therefore real, and they are strictly below $-1$ because all coefficients in (3) are nonnegative, the constant is positive, and the integral is positive on $[-1,1]$. The same conclusion for degrees zero through two follows by sending extra shifts to infinity after normalizing their factors. Restoring the positive normalization gives precisely a member of $\mathcal K$.

This covers every cubic pair, including pairs outside the derivative subclass. For example $(u+1)(u+2)^2$ is outside it. A primitive with only real roots would have to vanish at $-2$, by strict decrease of the logarithmic derivative off the roots of a real-rooted polynomial. The resulting primitive is $(u+2)^3((u+2)/4-1/3)$ with a root at $-2/3$. A primitive of this polynomial input can only be polynomial. 

For higher degrees the sign of the deletion outputs at a root of the smaller product requires a new argument. The quadratic calculation does not supply it. No claim is made here for two general higher-degree inputs or for all series-parallel graphs.
