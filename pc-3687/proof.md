# Two inverse singularities outside the physical ray and a nonuniformity test

## Result and scope

Consider [PC-3687](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3687) and Gadde and Jain, [arXiv:2502.18033](https://arxiv.org/abs/2502.18033), Definition 5 and §§6.1, 7. Call a test *finite-stretch* if for every finite $T$ one asks for an open connected neighborhood of the first $T$ units of the pole ray on which the speeds of **all** the zeros are bounded away from ordinary finite ramification. More precisely one may remove arbitrarily small neighborhoods of the finitely many ramification values on the compact stretch and shrink the tube. The bound can depend on $T$ and the removed neighborhoods. The amplitude stays fixed as $T$ increases.

**Theorem.** Even for equally spaced simple poles, positive residues and crossing, this test permits both of the following phenomena, in separate explicit examples.

* On one connected continuation of a zero, distinct square-root branch values accumulate at a finite real value strictly below the first pole.
* A zero has infinitely many distinct determinations over **one fixed punctured disc**, produced by winding about its center. It escapes as the square of a logarithm.

In each case the indicated continuation can be reached from the physical ray. The singularities do not intersect that ray. In fact, near every finite physical interval the high zeros are simple translates with a uniformly decaying correction. A separate pole-slope identity detects exponentially large regular speeds in these examples. We make **no PIE counterexample claim**. This addresses a weakening of both assumptions' common hypothesis. It leaves the question under Definition 5 open. In particular we distinguish bounds on compact intervals from a bound on the whole domain and do not infer unboundedness of a single specified global sheet from a sequence of possibly different germs.

## 1. Formulas and residues

Use dimensionless variables $x=s-\lambda,\ y=t-\lambda$ with $\lambda=4m_\phi^2+1/8$. In both examples put
$$
 M(x,y)=-(x+a)(y+a)B(-x,-y)
       +\epsilon\,[g(x)+g(y)-g(-a)], \qquad
 B(u,v)=\Gamma(u)\Gamma(v)/\Gamma(u+v).
$$
Take sufficiently small fixed $\epsilon>0$. The choices are

* A. $a=1,\quad g(x)=\pi/[\sqrt{x}\sin(\pi\sqrt{x})(x-2)(x-3)]$.
* L. $a=7/8,\quad g(x)=\Gamma(b+\sqrt{x}/4)\Gamma(b-\sqrt{x}/4)$ with $b=3/4$.

Evenness in the square root gives single-valued meromorphic functions. Both amplitudes are real under conjugation and symmetric. At any nonnegative integer $n$ the $x$-residue is
$$
 P_n(y)=(n+a)(y+a)\prod_{j=1}^n(1+y/j)+\epsilon r_n,\qquad r_n=\operatorname{Res}_{x=n}g(x).
$$
In A the residues are bounded, with $r_0=1/6$, $r_{j^2}=2(-1)^j/[(j^2-2)(j^2-3)]$ for $j\ge1$, and two more simple poles at 2,3. In L the only poles are $n=16(j+b)^2$, $j\ge0$, with
$r_n=32(j+b)(-1)^{j+1}\Gamma(2b+j)/j!=O((1+n)^{3/4})$.
At $y\ge-1/8$ the unperturbed residue is at least $c(1+n)^{7/8}$, by evaluation at the left endpoint and the gamma quotient asymptotic. Thus all residues are strictly positive throughout the required range. There are no other poles.

## 2. All finite physical stretches

Clear poles by the entire numerator $M/(\Gamma(-x)\Gamma(-y))$. At pole values this specifies the limiting zero germs, including zeros cancelling poles. No vertical fibre is identically zero. At $y=N$ this follows from $P_N$, and away from those values it follows from the residues at integers outside the support of $r_n$ unless $y$ is a negative integer or $-a$. At a negative integer the unperturbed term is rational in $x$, and at $-a$ only $\epsilon g(x)$ survives.

Work on a bounded closed complex tube about $[0,T]$ in $\Re y>-1/8$, with room to shrink it. Outside a fixed narrow cone about $x>0$ and for $|x|$ large, divide by $\Gamma(-y)$ only. The unperturbed term has modulus at least $c_T |x|^{7/8}$ by Stirling, whereas $g(x)$ decays exponentially in $|\sqrt{x}|$ times a power and the regularized perturbation stays bounded. Within the cone multiply this last normalization by $\sin\pi x$, an equivalent local clearing. The main term is
$$
 -(x+a)(y+a)\frac{\Gamma(1+x+y)}{\Gamma(1+x)}\sin\pi(x+y).
$$
The perturbation in this normalization is $O_T((1+|x|^{3/4})e^{\pi|\Im x|})$. Indeed, for L use
$$
 g(x)=\frac{\pi\,\Gamma(b+v)}{\Gamma(1-b+v)\sin\pi(b-v)},\qquad v=\sqrt{x}/4 .
$$
The quotient is $O(|x|^{1/4})$. Near a zero of the denominator sine, the numerator sine $\sin\pi x$ cancels the inverse distance at cost $O(|x|^{1/2})$ in addition to its exponential factor, since $16(j+b)^2$ is integral. Away from these zeros the reciprocal sine is bounded. The same cancellation in A gives $O(|x|^{-2}e^{\pi|\Im x|})$ for $g(x)\sin\pi x$.

Off the discs $|x+y-l|<1/4$ about large integers $l$, the main term dominates by the sine lower bound and Stirling. On each disc boundary Rouché gives one simple zero. Thus, uniformly on a smaller tube,
$$
 x_l=l-y+O_T(l^{-1/8}),\qquad x_l'=-1+O_T(l^{-1/8}).
$$
The first error follows by evaluating the sine at the root, the second by Cauchy on a slightly larger tube. The rest lie in a fixed compact set. Locally Weierstrass preparation and reduction of repeated factors give finitely many convergent Puiseux germs. Compactness, with a slightly smaller closed tube, gives only finitely many finite branch values there and bounded speeds away from their neighborhoods. This proves the stated test.

## 3. Accumulating simple ramification in A

Put $y=-1+\delta$. For $|x|$ large and at distance at least $1/16$ from the nonnegative integers,
$$
 M(x,-1+\delta)=\epsilon g(x)+A(x)\delta+
 O((1+\log |x|)|\delta|^2),\qquad A(x)=(x+1)/x+\epsilon g'(-1).
$$
Indeed the beta coefficient after extracting $\delta$ at zero uses $B(-x,1)=-1/x$. For $|\delta|\le 2/(1+\log |x|)$ it is bounded by the gamma ratio estimate and, in the positive cone, the reflection formula with bounded sine ratio. Cauchy's estimate on half this disc gives the displayed remainder. Write $a_*=1+\epsilon g'(-1)>0$. Here $g(x)=O(|x|^{-2})$ by the same distance estimate as above. Rouché on $|\delta|=C\epsilon |g(x)|$ with a sufficiently large constant gives a simple, holomorphically varying root
$$
 H(x)=-\epsilon g(x) A(x)^{-1}(1+O(|g(x)|(1+\log |x|))).
$$
The discs removed around the poles do not disconnect the far exterior component joining the negative ray to the gaps between successive integers.

Let $J=j+1/2$, $x=J^2+u$ and $u_*=10/\pi^2$. On $|u-u_*|\le 1/8$ the distance condition holds since $J^2$ has fractional part $1/4$. Here $g=O(J^{-5})$. On $|u-u_*|\le1/16$ Cauchy applied to the relative error gives
$$
 \begin{split}
 J^2H'/H&=J^2(g'/g-A'/A)+o(1),\\
 g'/g&=-\frac{\pi\cot(\pi\sqrt{x})}{2\sqrt{x}}
 -\frac1{2x}-\frac1{x-2}-\frac1{x-3},\\
 J^2H'/H&=\frac{\pi^2}4u-\frac52+o(1).
 \end{split}
$$
The last estimate is uniform by expansion at $J$. There is exactly one critical point counted with multiplicity in the smaller disc for each large $j$. It is real by conjugation and simple. Its value is
$(-1)^{j+1}(\epsilon\pi/a_*)J^{-5}(1+o(1))$.
These nonzero values have 0 as an accumulation point, hence contain infinitely many distinct values. They give ordinary square-root ramification of the inverse at projected values tending to $y=-1$. All the ramification points lie on the same connected analytic graph. One can join regular points along this graph avoiding the discrete critical set, so this assertion concerns continuation of a single germ.

## 4. Infinite winding in L

Set $x=-z^2$, $\Re z>0$, $y=-a+\delta$, $\kappa=\pi/4$. In the region $\Re z\ge c_0\log |z|$, with e.g. $c_0=1/10$, use principal logarithms for $z$. Uniformly as $|z|\to\infty$ and $|\delta|\le 1/32$,
$$
 \begin{split}
 g(-z^2)&=\pi z^{1/2}e^{-\kappa z}(1+O(|z|^{-\eta})),\\
 M(-z^2,-a+\delta)&=\epsilon g(-z^2)+\delta F(z,\delta),\\
 F(z,\delta)&=(z^2-a)\frac{\Gamma(z^2)\Gamma(a-\delta)}{\Gamma(z^2+a-\delta)}
 +\epsilon\,\frac{g(-a+\delta)-g(-a)}{\delta}\\
 &=\Gamma(a-\delta)z^{1/4+2\delta}(1+O(|z|^{-\eta}))
 \end{split}
$$
for some $\eta>0$. The difference quotient is removable. For the first line reflect one gamma factor to use a quotient with large argument $iz/4$ or $-iz/4$, choosing the one in the closed right half-plane. The sine's smaller exponential gives relative error $O(e^{-\pi\Re z/2})$. The main coefficient is $2\pi/4^{1/2}$. For the last line, if $z^2$ approaches the negative axis, reflection replaces the quotient by $\Gamma(1-z^2-a+\delta)/\Gamma(1-z^2)$ times $\sin\pi(z^2+a-\delta)/\sin\pi z^2$. The latter differs from $e^{\mp i\pi(a-\delta)}$ by an exponentially small error for $\pm\Im z^2>0$ in that cone. This restores the principal power of $z^2$. Elsewhere use Stirling directly. The bounded second term in $F$ is relatively $O(|z|^{-3/16})$. The exact ratios to the leading terms are holomorphic and close to one throughout the region.

Write $\delta=-e^{-w}$ on the universal cover, $p(\delta)=1/4-2\delta$ and $C(\delta)=\epsilon\pi/\Gamma(a-\delta)$. Choose $\log C$ real at zero. Taking the small logarithms of the exact error factors, solve
$$
 \kappa z=w+p(\delta)\log z+\log C(\delta)+R(z,\delta),\qquad
 R=O(|z|^{-\eta}).
$$
Exponentiation gives the original zero equation. For **every** $\Re w>L$ with $L$ sufficiently large, there is a unique simple solution within distance 1 of
$$
 z_0=\kappa^{-1}\{w+p(\delta)\log(w/\kappa)+\log C(\delta)\}.
$$
Indeed $\Re p\ge3/16$ and the arguments stay bounded, so this disc is in the region of the estimates, including for unbounded $\Im w$. The equation on the disc is $\kappa(z-z_0)=O(\log|w|/|w|+|w|^{-\eta})$. Rouché gives the claim and even $z-z_0=o(1)$. Local uniqueness gives holomorphic gluing. At $w+2\pi i k$ with distinct integers $k$, the same $z$ cannot solve two equations, since all terms except $w$ use the same single-valued functions of $z,\delta$. Squaring is injective in the right half-plane. Hence there are infinitely many distinct continuations under winding on a fixed disc. Along a radius $x\sim-\kappa^{-2}w^2$.

## 5. Connection to physical germs

Here are details to exclude disconnected extra components. Fix a sufficiently small $h>0$. For real $x\le-a-h$ the beta coefficient $-(x+a)B(-x,a)$ of $\delta=y+a$ is positive. Along any compact part of that half-line the simple unperturbed zero $\delta=0$ persists for small $\epsilon$. In A this connects at a fixed sufficiently large negative $x$ to §3, whose estimates are uniform for small $\epsilon$. In L along $x=-z^2$ for real large $z$ the coefficient grows like $z^{1/4}$ and the constant term is exponentially small. On $|\delta|\le1/(1+\log z)$ the beta coefficient has modulus bounded below by $c z^{1/4}$ by §4. Rouché gives one small root there, joined on a compact overlap to the preceding branch. The real large-$w$ solutions of §4 lie on it by uniqueness and conjugation.

Near $u=x+a=0,\ v=y+a=0$, division by the nonzero beta factor gives
$uv=\epsilon Q(u,v)$, with $Q$ analytic and $Q(0,0)=g(-a)/B(a,a)\ne0$. This is an ordinary smoothed crossing. Explicitly the coordinates $U=u/Q(u,v),\ V=v$ are biholomorphic near zero and $UV=\epsilon$ is connected inside a sufficiently small fixed bidisc. The two perturbed arms at $u=-h$ and $v=h$ belong to this one piece for sufficiently small $h,\epsilon$ in that order. Finally the unperturbed root $x=-a$ is simple along $-a+h\le y\le0$ after clearing the pole at zero, since $a-y>0$. It persists to $y=0$. On the connecting arcs isolated critical points of the projection can be bypassed on the smooth curve. This completes the accessibility claim.

## 6. Why the uniform test is stronger

There is a useful necessary slope test independent of the preceding tract analysis. Replace the bracket in §1 by any symmetric perturbation $D(x,y)$ holomorphic at the probe points $(-k,N)$ below. Let $2\le k\le N$. With the $y$ pole cleared by $y-N$, at $x=-k$ the main term has a simple zero of slope $-1$ because its local zero divisor is $x+y=N-k$. Its $x$ derivative is
$$
 P_{N,0}'(-k)=(N+a)(a-k)\frac{(-1)^{k-1}}{k\binom Nk}.
$$
This follows by deleting the factor $1+x/k$ in the residue product and differentiating it. Implicit differentiation gives **exactly**
$$
 f'(N)=-1-\frac{\epsilon D(-k,N)}{P_{N,0}'(-k)} .
$$
In particular a common speed bound at these regular germs forces $D(-k,N)=O(N/\binom Nk)$ for central $k$, for each fixed nonzero $\epsilon$.

Take $N=(4h+1)^2+1,\ k=N/2$, with $h$ a large positive integer. These $N$ are poles of the beta part alone. In A, $g(-k),g(N)\to0$ and $g(-a)\ne0$. In L, $g(-k)\to0$ and $|g(N)|\asymp N^{1/4}$ by reflection since $b-\sqrt N/4=1/2-h+o(1)$. Both examples violate the necessary bound exponentially. The germs tested are individually regular. The calculation locates the missing global control precisely and rules out a repair by simply decreasing the fixed coupling.

## Checks and limits

`check.py` checks the residue derivative by direct rational products, the regular-speed growth on a sample subsequence, the critical-point offset for the leading A factor, and positivity of the two powers in L by exact exponent comparisons. It supplies diagnostics only. The analytic continuation and uniform estimates are proved above. No bound on all of an unbounded PIE domain or resolution of Assumptions 1 or 2 under the original hypothesis follows.
