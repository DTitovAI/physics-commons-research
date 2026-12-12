# A minimum-pressure test and two bounds for a reversing bearing

Denis Titov (Independent researcher) · PC-90025 · 13 December 2026

## Theorem

At $\Lambda=120$, $p_a=1/5$ the following bounds hold in the continuum model of [PC-90025](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90025).

$$
 W_{\rm net}\le 1.635123211116,\qquad
 W_{\rm net}-\frac{10000}{3497}F \le -0.000016619415 .
 \tag{1}
$$

Thus for positive load the effective friction coefficient is strictly greater than $0.3497$. This answers both bound targets in part (b). It gives neither a texture record nor a one-percent bracket on the optimum.

Use the strip $\Omega=\mathbb T^1\times(0,1)$ of area one. Suppose $1\le h\le 5/2$ is measurable, $h(-x,y)=h(x,y)$ and the solution satisfies the streamline condition $h\theta\ge1$ almost everywhere. The argument does not need centerline symmetry. For Lipschitz thickness the streamline condition follows from the weak equation as recalled in Section 5. Thus the result applies to every stated weak solution for the primary Fourier class and the specified extension. No uniqueness of the cavitation solution is required.

## 1. Two pressures, three integral identities

All unmarked integrals are over $\Omega$. Put $a=h^3$, $P=p/120$, $c=p_a/120$ and $m=h\theta$. The assumptions give $P\ge0$, $1\le m\le h$, $P(h-m)=0$ and

$$
 \int a\nabla P\cdot\nabla\phi=\int m\phi_x .
$$

Tests have zero trace at $y=0,1$ and are periodic in $x$. The pressure has trace $c$. Reflect $Q(x,y)=P(-x,y)$, $n(x,y)=m(-x,y)$ and set
$$
 S=(P+Q)/2,\quad O=(P-Q)/2,\quad r=|O|,\quad q=S-r=\min(P,Q),\quad
 \delta=(m-n)/2,\quad M=(m+n)/2.
$$
The reflected equation has right side $-\int n\phi_x$. Consequently the equations for $S,O$ have fluxes $\delta,M$ respectively. Test them by $S-c,O$, then test the $S$ equation by $q-c$ to obtain
$$
 \int(a|\nabla S|^2-\delta S_x)=0,\quad
 \int(a|\nabla O|^2-M O_x)=0,\quad
 \int a\nabla S\cdot(\nabla S-\nabla r)=0. \tag{2}
$$
For the last identity the mass difference is zero wherever $q>0$, and $\nabla q=0$ a.e. on $\{q=0\}$ by Sobolev locality. This is the extra restriction imposed by pairing the two pressures. The three multipliers of (2) will be **constants**.

Write $d=1/2-y$. Testing with a function of $y$ alone gives $\int_0^1 aS_y\,dx$ constant in $y$ as a distribution. For bounded $g$ odd and $b$ even in $d$ we therefore have
$$
 \int g(d)a S_y=\int b(d)O_x=0.
$$
The second equality uses periodicity alone. Integration by parts and reflection give
$$
 W_{\rm net}/120=\int dS_y,\qquad
 F=\int\left[M/h^2+3a\left(|\nabla S|^2+|\nabla O|^2\right)\right]. \tag{3}
$$
For friction use the dissipation formula of the problem, obtained by testing with $P-c$, and average the integrand with its reflection.

## 2. A transverse test using two zero traces

Take a continuous odd piecewise affine function $T(d)$, with nonnegative, even, piecewise constant derivative $t(d)$. On $0<x<1/2$ put $\xi=1/4-x$, and on $1/2<x<1$ put $\xi=3/4-x$. Write $w=|\xi|$. Odd periodic $O$ has zero trace at $x=0,1/2$, and $r$ also has zero trace at both supply edges. Integration by parts first in $y$ and then on each half-period in $x$ gives
$$
 \int T r_y =\int t r=\int t\xi r_x\le\int t w|O_x|. \tag{4}
$$
In particular we can add $-T r_y+t w|O_x|$ to an integrand for an upper bound on its integral. Neither (2) nor (4) involves differentiating a free boundary.

## 3. Pointwise maximization

Bound $W_{\rm net}/120-\lambda F$ for $\lambda\ge0$. Use (3), subtract $g a S_y+bO_x$, add the integrand from (4), and subtract $\alpha,\beta,e$ times the three integrands in (2), in order. Define
$$
 A=\alpha+e+3\lambda,\quad B=\beta+3\lambda,\quad
 D=AB-e^2/4,\quad C=A+B-e,\qquad X=d-ga .
$$
The supplied constants satisfy $A,D,C>0$. The integral to be bounded from above now has integrand
$$
 X S_y-T r_y+\alpha\delta S_x+(\beta M-b)O_x+t w|O_x|
 -a\left(A|\nabla S|^2+B|\nabla O|^2-e\nabla S\cdot\nabla r\right)
 -\lambda M/h^2. \tag{5}
$$

**Both masses full.** If $m=n=h$, then $\delta=0$. At almost every point $\nabla r=\sigma\nabla O$ with $\sigma=\pm1$, including the zero set of $O$ where both derivatives vanish. Maximize (5) over the two derivative pairs independently. For linear terms $Yu+Zv$ against $a(Au^2+Bv^2-euv)$ the maximum is $(BY^2+eYZ+AZ^2)/(4aD)$. In the horizontal direction use either sign for the absolute value. This gives the bound
$$
 E_1=\frac{BX^2-eXT+AT^2+A(|\beta h-b|+wt)^2}{4aD}-\frac{\lambda}{h}.
$$

**One pressure zero.** If one mass is deficient and the opposite pressure is positive, the deficient pressure and its gradient vanish almost everywhere on this set. The other mass equals $h$. Write $l$ for the deficient mass, $1\le l\le h$. Now $\nabla r=\nabla S$, $\nabla O=\sigma\nabla S$ and $\delta=\sigma(h-l)/2$ with the same sign $\sigma$. At fixed derivatives and sign, (5) is affine in $l$. The endpoint $l=h$ already satisfies the first bound. At $l=1$ maximize over $\nabla S$ and $\sigma$ to get
$$
 E_2=\frac{(X-T)^2+(|\alpha(h-1)/2+\beta(h+1)/2-b|+wt)^2}{4aC}
       -\lambda\frac{h+1}{2h^2}.
$$

**Both pressures zero.** Both gradients vanish almost everywhere there, so (5) is at most $-\lambda/h^2\le-4\lambda/25=E_3$. These three cases cover the domain up to a null set.

## 4. A finite certificate for the whole interval

The maximum of $E_1,E_2,E_3$ over $1\le h\le5/2$ is an even function of $d$. Under uniform area measure, $|d|$ and $w$ have independent uniform laws on $[0,1/2]$ and $[0,1/4]$. Use the two arrays in [multipliers.json](multipliers.json), with every integer divided by $10^7$. The global triple is $(\alpha,\beta,e)$. The arrays for $g,b$ are values at $d=i/(2N)$ with linear interpolation, $N=50$. Take $T(0)=0$ and use the slope array on successive slabs.

For each fixed $h$ use both signs in place of the absolute-value expression by maximizing the square of $z\pm wt$ for the corresponding signed $z$. On a closed slab using its own slope, the resulting functions are convex in $(d,w)$. They are positive quadratic forms in affine functions plus constants. Taking their supremum preserves convexity. Divide $w$ into 20 equal intervals. On each rectangle its four corner values, bilinearly interpolated, dominate the function by two applications of convexity. The mean is bounded by the average of corner bounds. Each side of a slope discontinuity uses its own value.

At a corner and either sign write $E_i=P_i(h)/h^3$ for $i=1,2$. The numerator has powers $0,1,2,3,6$. The [exact checker](certificate.py) takes the degree-six Bernstein coefficients of both numerator and denominator on the **whole** thickness interval. For $h=1+3u/2$ the coefficient at index $i$ of $h^j$ is
$$
 \sum_{s=0}^{\min(i,j)} {j\choose s}(3/2)^s {i\choose s}/{6\choose s}.
$$
The denominator coefficients are positive. The ratio of polynomials is a convex combination of the corresponding coefficient ratios. The largest ratio is rounded **up** to a multiple of $10^{-10}$, including for negative values. The larger of all these bounds and the rounded $E_3$ is used at each corner.

The [second calculation](audit.py) works directly with the two-dimensional optimizers, evaluates at the thickness endpoints and checks that those endpoints suffice in this certificate. If $H$ is the largest endpoint bound including $E_3$, substitute $h=(1+5z/2)/(1+z)$. For all four branches the polynomial $(1+z)^6h^3(H-E_i)$ has degree at most six. Interpolation at $z=0,\ldots,6$ recovers every coefficient exactly. All are nonnegative, hence the bound holds throughout $z\ge0$ and at the endpoint by continuity. There are $50\cdot2\cdot21\cdot4=8400$ polynomials for each target. Both calculations give the same rational upper bounds after averaging and multiplying by 120.

| $\lambda$ | Upper bound for $W_{\rm net}-120\lambda F$ |
|---|---|
| $0$ | $408780802779/250000000000$ |
| $1/(120\cdot0.3497)$ | $-3323883/200000000000$ |

This yields (1). Floating-point searches for multipliers play no role in verification.

## 5. Mass condition for Lipschitz thickness

This step follows the proposer's [Revision 1, Lemma 1](https://github.com/xallace/physics-commons-tribo-jfo-2d/blob/cbcd88a09fa7d10aea36646f5bf3a21971c58f83/log.md). Here are details of the slice argument. For $h$ Lipschitz define $G(y)=\int aP\,dx$. Then $G$ has a continuous representative with positive boundary values and $|G'-J|\le \|a_y/a\|_\infty G$ for the constant $J=\int aP_y\,dx$. The differential inequality from the lower edge for $J\ge0$ or the upper edge for $J<0$ makes $G>0$ everywhere. Almost every horizontal slice has a set of positive length on which $P>0$.

Let $\eta_\epsilon(P)=\min(P/\epsilon,1)$. Test the weak equation with $\phi(1-\eta_\epsilon(P))$ for nonnegative smooth interior $\phi$. The diffusion term containing $\eta_\epsilon'$ is nonpositive and the remaining diffusion term tends to zero by locality. The mass side is
$$
 \int m(1-\eta_\epsilon)\phi_x-\int h\phi\,\partial_x\eta_\epsilon
 =\int m\phi_x+\int h_x\phi\,\eta_\epsilon,
$$
since $m=h$ on $\{P>0\}$. Thus $\partial_x m\ge\mathbf1_{P>0}h_x$ as distributions. On almost every slice the same distributional inequality holds by testing with products and using a countable dense collection of nonnegative tests. In particular the slice is of bounded variation and can jump only upward. From a Lebesgue point of $\{P>0\}$ before a target point where $P=0$, integrate the inequality forward along the periodic slice. One may take starting points with $m=h\ge1$ approaching the last essential point of $\{P>0\}$ before the target. The integral of $\mathbf1_{P>0}|h_x|$ over the intervening arc tends to zero, even if that last point is the target itself. This gives $m\ge1$ at almost every target.

## Credit and scope

The model, physical mass condition, energy formula, baseline rational bounds $1.82814531$ and $0.187229$, and the use of Bernstein certificates in this problem are from [the proposal and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/617) and its [pinned verification package](https://github.com/xallace/physics-commons-tribo-jfo-2d/tree/cbcd88a09fa7d10aea36646f5bf3a21971c58f83). The claimed improvement uses the minimum-pressure identity, the half-period estimate and the coupled local maximizations above. The results concern every admissible weak solution in the stated class, without an existence assertion for arbitrary measurable thickness.
