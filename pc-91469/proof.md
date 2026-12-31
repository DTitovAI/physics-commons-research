# Rigidity from the first singularity of a continued hanging-rope transform

Denis Titov · PC-91469 · Partial result

## 1. Statement

Take the two suspensions, normalizations and real analyticity in [PC-91469](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91469). Write $s$ for mass measured from the free end, $X(s)$ for physical position and $q(s)=X'(s)$. Assume both complete lists are $j_i^2/4$, where $j_i$ are the positive zeros of $J_0$. A function described below as meromorphic on the plane is single valued and agrees with the physical germ on the whole physical interval. It may have poles off that interval. There is no assumption at infinity.

**Theorem.** Each of the following additional hypotheses separately implies $\rho=1$.

1. The physical density $\rho(x)$ is meromorphic on the plane.
2. The inverse density in mass coordinates $q(s)$ is meromorphic on the plane.
3. In each suspension normalize the $i$th mode to one at the tip, and let $c_i^*$ be its squared norm in mass measure. With $c_i=J_1(j_i)^2$, suppose for every $R>0$ that
   $$
   \sum_i e^{Rj_i}|1/c_i^*-1/c_i|<\infty .
   $$

In particular the first two alternatives cover polynomials and rational functions of unbounded degree in the respective coordinates, at arbitrary amplitude consistent with the question. Alternative 3 includes changing finitely many norming constants on each side, with no fixed mode list or smallness requirement. The theorem does not exclude a general analytic counterexample. In that case §5 below imposes a finite positive real singularity of the continued radial potential in each direction. Its type is quantified there.

The [proposers' note, §§1–3 and 7](https://github.com/DelicateNorman/two-hanging-spectra/blob/39e5c228cacd36ef7781bd2c934699d5c0bdab1d/proof.pdf) gives the endpoint data, exact finite deformations and local rigidity inside a fixed deformation family on one side. [Submission 15367](https://github.com/OpenRSI-Foundation/physics-commons/issues/15367) gives local crossing bounds using a few modes. The hypotheses here differ. For example, the finite-change consequence in item 3 needs a tail condition in **both** suspensions. The argument below continues the mass maps using the actual norming data, including an infinite tail for items 1 and 2.

## 2. Radial normal form

Use the endpoint and travel conclusions of the proposers' Theorem B. They give $q(0)=q(1)=1$ and $\int_0^1\sqrt{q(s)/s}\,ds=2$ in each orientation. In one orientation put
$$
 \sqrt t=\tfrac12\int_0^s\sqrt{q(v)/v}\,dv,\qquad
 s=S(t),\quad b(t)=\sqrt{S'(t)},\quad X_t(t)=\frac{d}{dt}X(S(t)).
$$
Here $S$ is analytic on the closed interval, since the squared integral is analytic at zero with derivative one and is strictly increasing with positive derivative elsewhere. Then
$$
 S(0)=0,\quad S(1)=1,\quad b(0)=b(1)=1,\quad
 q(S)=\frac{S}{t b^4},\qquad X_t=\frac{S}{t b^2}. \tag{1}
$$
With $L f=(t f')'$, multiplication of the displacement in mass coordinate by $b$ gives the equation for $y=b\,u(S)$,
$$
 -Ly+Vy=\lambda y,\qquad V=(Lb)/b .
$$
Indeed $s/q=t b^4$, so before multiplication the equation is $-(t b^2 u_t)'=\lambda b^2 u$. The change preserves the norm and tip normalization. Use bounded solutions at zero and the Dirichlet condition at one. The free solutions $\phi_i(t)=J_0(j_i\sqrt t)$ have squared norms $c_i$ in $dt$ and form a complete orthogonal system, by the radial Dirichlet Laplacian on the disk. The same completeness holds for the bounded real potential, with the same radial boundary condition. Equivalently the finite-energy realization at zero excludes the logarithmic solution. At any spectral parameter the regular solution is unique given its value at zero by integrating $L$ twice with zero initial flux.

We give the continuation argument in detail since a general real analytic $q$ need not be entire. No global analytic continuation of the input density is used in §§2–5.

## 3. An analytic triangular transformation and its spectral tail

### 3.1 Construction

There is a real analytic kernel on the closed triangle $0\le v\le t\le1$ satisfying
$$
 (L_t-L_v)K=V(t)K,\qquad D(t)+2tD'(t)=V(t),\qquad D(t)=K(t,t). \tag{2}
$$
The operator $T=I+K$, with integration from 0 to $t$, takes the regular free solutions to the perturbed ones. In fact integration by parts gives $(-L+V)T=T(-L)$, with the diagonal term canceled by (2) and the zero-end terms killed by the coordinate factor in $L$. The normalization is unchanged.

Here is a proof of the analytic assertion.

* At the origin solve by homogeneous polynomials $K_n=\sum_{i=0}^n a_i t^{n-i}v^i$. If $V_n$ is the Taylor coefficient of $V$, the equations are
  $$
  \sum_i a_i=V_n/(2n+1),\qquad (n-i)^2a_i-(i+1)^2a_{i+1}=f_i,\quad 0\le i<n,
  $$
  for $f$ the coefficients of degree $n-1$ of $VK$. The null vector of the differences is $p_i=\binom ni^2$. After division by $p_i$ the unknowns have successive differences $f_i/[(n-i)^2p_i]$. A unit difference with zero weighted mean contributes at most $2\min(\sum_{j\le i}p_j,\sum_{j>i}p_j)$ to the original coefficient sum in absolute value. Dividing by $(n-i)^2p_i=(i+1)^2p_{i+1}$ bounds the multiplier by $8/(n+1)$, using the increasing or decreasing half of the binomial row. Thus the series of coefficient norms is majorized near zero by $V_+(r)/(1-8r V_+(r))$, $V_+(r)=\sum |V_n|r^n$. This gives convergence and the diagonal equation fixes the remaining constant at each order.
* In variables $z=\sqrt t$, $r=\sqrt v$ away from zero, $G=\sqrt{zr}\,K(z^2,r^2)$ satisfies
  $$
  G_{zz}-G_{rr}=(4V(z^2)-1/(4z^2)+1/(4r^2))G .
  $$
  With $\xi=z+r,\ \eta=z-r$ this is $G_{\xi\eta}=aG$. Start on a short line $\xi=\xi_0$ in the preceding neighborhood and on $\eta=0$ with the known analytic diagonal. On a strip $0\le\eta\le\delta<\xi_0/2$, $\xi_0\le\xi\le2$ take $\delta$ small enough that the coefficient extends analytically to a neighborhood of this rectangle. Integrating twice from its two initial edges gives a convergent analytic Volterra iteration (the iterated bounds have the factor $1/(n!)^2$ on a slightly thickened rectangle). It agrees with the germ by the same integral equation. This supplies an analytic collar of the characteristic boundary through $z=1$.
* For the axis and interior use $U(z,y)=\sqrt z\,K(z^2,|y|^2)$, $y\in\mathbb R^2$. It solves
  $$
  U_{zz}-\Delta_y U=(4V(z^2)-1/(4z^2))U .
  $$
  Start at a small positive $z_0$ with analytic data on the closed disk $|y|\le z_0$ from the tip construction. Shrink $\delta$ so that $z_0>2\delta$ and the collar is available wherever $0\le z-|y|\le\delta$ from now on. From a time $a$ with data on $|y|\le a$ advance by $h\le\delta/4$ on $|y|+h<a$. The free velocity propagator there is
  $$
  P_h f(y)=\frac h{2\pi}\int_{|\omega|<1}\frac{f(y+h\omega)}{\sqrt{1-|\omega|^2}}\,d\omega .
  $$
  Use $\partial_h P_h$ for displacement and iterate the Duhamel integral with $P_{h-v}$ for the displayed time-dependent potential. On compact subcones this is analytic. Indeed for slightly complex $(y,h)$ the iterated shifts are sums of real unit-disk vectors times nonnegative fractions of $h$ totaling at most one in the fractions. They stay in a common complex neighborhood of the real data disk. The coefficient is analytic away from $z=0$, and the ordered integrals converge normally by factorial bounds. The new solution agrees with the collar by analytic Cauchy uniqueness near the initial cut and continuation through their connected overlap. The disk and collar cover the entire next section since $2h<\delta$. Rotation invariance and analyticity at the axis give analyticity in $|y|^2$ there by the invariant homogeneous Taylor polynomials. Finitely many advances finish the triangle.

### 3.2 Exponential decay forced by the spectrum

The inverse $T^{-1}=I+U$ has an analytic lower-triangle kernel by the Volterra series (on a small complex neighborhood use straight integration segments and factorial bounds). Here $U$ denotes this inverse kernel only. Since the transformed eigenfunctions vanish at one, completeness of $\phi_i$ gives $K(1,v)=0$ and hence $U(1,v)=0$. Let
$$
 I+F=T^{-1}(T^{-1})^* .
$$
On the lower triangle its continuous symmetric kernel for $F$ is
$$
 F(t,v)=U(t,v)+\int_0^v U(t,w)U(v,w)\,dw .
$$
The two triangles agree on the diagonal. In particular $F(1,v)=0$. Orthogonality of $T\phi_i$ gives $F\phi_i=(c_i/c_i^*-1)\phi_i$ by inverting $T^*T$. Thus $L_t F=L_v F$ in the open lower triangle. To see this, test against products of compactly supported smooth functions in the interior of the square. The diagonal operator commutes with the free operator on its spectral domain, so the identity holds distributionally and then classically off the diagonal. All lower-triangle derivatives extend to its closed edges by the kernel formula.

Put $H(t)=F(t,0)$. For every $p\ge0$, $L^pH(1)=(L_v^pF)(1,0)=0$. Evaluating the eigenrelation at zero and integrating by parts $p$ times gives
$$
 \left|c_i/c_i^*-1\right|
 =\left|\int_0^1 H(t)\phi_i(t)\,dt\right|
 \le (4/j_i^2)^p\,\|L^pH\|_\infty .
$$
All boundary terms vanish by these endpoint identities and regularity. Cauchy's inequalities in $p$ nested neighborhoods of the interval, each step shrinking the available radius by a fixed constant divided by $p$, give $\|L^p H\|\le C(C_1 p^2)^p$. Taking $p=\lfloor\epsilon j_i\rfloor$ for sufficiently small fixed $\epsilon>0$ gives exponential decay. Since $c_i\sim 2/(\pi j_i)$ by the standard large-argument Bessel asymptotic, we obtain
$$
 \tau_i:=1/c_i^*-1/c_i=O(e^{-\sigma j_i}) \quad\text{for some }\sigma>0. \tag{3}
$$
This does not supply every exponential rate in hypothesis 3.
## 4. Continue the mass using a signed Gram matrix

Drop indices with $\tau_i=0$. If none remain, $F=0$ and $T(I+F)=(T^{-1})^*$ is upper triangular, so $K=0$. Then $b=1$ and (1) gives uniform density. Otherwise set
$$
 \Phi_i(t)=\sqrt{|\tau_i|}\,\phi_i(t),\qquad J=\operatorname{diag}(\operatorname{sgn}\tau_i),\qquad
 A(t)=\int_0^t\Phi\Phi^T,\qquad g(t)=\int_0^t\Phi,\qquad C(t)=(J+A(t))^{-1}.
$$
Use the bilinear transpose in holomorphic formulas. By (3) and the angular integral for $J_0$, $|\phi_i(t)|\le e^{j_i|\operatorname{Im}\sqrt t|}$, so $\Phi$ is holomorphic into $\ell^2$ in a neighborhood of the entire positive ray including zero. One can take $|\operatorname{Im}\sqrt t|<\sigma/4$, a convex parabolic domain. Thus $A$ is analytic in trace norm. Under hypothesis 3 these facts hold throughout the plane. On the physical square the spectral expansion gives $F(t,v)=\Phi(t)^T J\Phi(v)$ by uniform convergence.

Write $\Delta(t)=\det(I+JA(t))$. We use the elementary trace-class determinant properties and analytic inversion. For clarity, on any compact disk in the domain, the high-index block of $JA$ has uniformly small trace norm after sufficiently many coordinates are removed. Its identity perturbation has analytic inverse by the Neumann series and nonzero determinant by the convergent trace-log series. Block elimination leaves a finite Schur determinant. Equivalently take finite sections and pass to the limit in this factorization, using uniform trace-norm convergence. This proves local analyticity and the equivalence of zeros with failure of invertibility. Since $\Delta(0)=1$, the zeros are isolated and the finite Schur inverse shows $C$ is meromorphic. Off the zeros, finite-section differentiation and locally uniform convergence give
$$
 \Delta'/\Delta=\Phi^T C\Phi,\qquad C'=-C\Phi\Phi^T C.
$$

For real $t>0$, define $P_t a(v)=\Phi(v)^T a$ on $[0,t]$. Then $P_t^*P_t=A(t)$, and $I+P_t J P_t^*$ is invertible exactly when $\Delta(t)\ne0$ by the $I+AB,I+BA$ identity. On $0<t\le1$ this operator is the compression of the strictly positive $I+F$, so is bounded below by a positive constant. Taking the lower-triangle part of $T(I+F)=(T^{-1})^*$ gives
$$
 K(t,v)+F(t,v)+\int_0^t K(t,w)F(w,v)\,dw=0\qquad (v<t).
$$
Substitution and invertibility now give $K(t,v)=-\Phi(t)^T C(t)\Phi(v)$. Consequently
$$
 b=1-\Phi^T C g,\qquad S=t-g^T Cg,\qquad
 D=-\Delta'/\Delta,\qquad V=D+2tD'. \tag{4}
$$
Indeed the zero-energy solution is $T1=b$, and the derivative of the displayed $S$ is $b^2$ with the right initial value. The formulas extend meromorphically, with $Lb=Vb$ by continuation. They require the original germ only on the physical interval.

## 5. A forced real singularity for every putative nonuniform example

At one the Gram matrix is diagonal with entries $|\tau_i|c_i$. Every component of $g(1)$ on retained indices is nonzero, since $\int_0^1\phi_i=-4\phi_i'(1)/j_i^2\ne0$. The equality $S(1)=1$ states
$$
 0=\sum_i \frac{\tau_i}{1+\tau_i c_i}
       \left(\int_0^1\phi_i\right)^2 .
$$
The denominators are positive. Hence both signs must occur. Fix a negative index $l$.

There is a first zero $t_0>1$ of $\Delta$ on the positive real axis. In fact evaluate the form $I+P_t J P_t^*$ on $\phi_l$ extended to $[0,t]$. With $N_l(t)=\int_0^t\phi_l^2$ the value is
$$
 N_l(t)+\tau_l N_l(t)^2+
 \sum_{i\ne l}\tau_i\left(\int_0^t\phi_i\phi_l\right)^2 .
$$
The Bessel identity $N_l=t(J_0(j_l\sqrt t)^2+J_1(j_l\sqrt t)^2)$ gives growth of order $\sqrt t$. The sum is bounded for $t\ge1$. Indeed the Wronskian gives the cross integral up to sign as
$4t(\phi_i'\phi_l-\phi_l'\phi_i)/(j_i^2-j_l^2)$.
Here $\phi_i=O(j_i^{-1/2}t^{-1/4})$ and $\phi_i'=O(j_i^{1/2}t^{-3/4})$, uniformly by the fixed-order Bessel bounds. Use (3). Thus the form eventually has a negative direction. After unitary rescaling to the unit interval the family is norm continuous and identity plus compact, so it passes through a zero eigenvalue. This proves the assertion.

If the determinant zero has multiplicity $r\ge1$, (4) gives $V=2rt_0/(t-t_0)^2+O((t-t_0)^{-1})$. Write $b\sim c(t-t_0)^h$, $c\ne0$. Since $b$ is meromorphic, comparison in $Lb=Vb$ forces
$$
 h(h-1)=2r,\qquad h\in\mathbb Z,\qquad h\le-1\quad\text{or}\quad h\ge2 . \tag{5}
$$
A cancellation in the formula for $b$ cannot be ignored. In particular the second option in (5) must be tested too. The function $S$ is real, strictly increasing up to $t_0$ by $S'=b^2$, and is greater than one there for $1<t<t_0$. Isolated zeros of $b$ before $t_0$ are harmless for this statement.

## 6. Two density obstructions

### 6.1 Physical density

Suppose $\rho$ is meromorphic on the plane. In a neighborhood of the physical interval let $x(t)=X(S(t))$, and continue along paths bypassing any zeros or poles in (1), using
$$
 x'=\frac{S}{t b^2},\qquad \rho(x(t))=\frac{t b^4}{S}. \tag{6}
$$
The first formula defines a local primitive along such paths. The second persists by the meromorphic identity theorem, because the outer function is globally single valued at finite arguments. It suffices to take one path to a small slit neighborhood of $t_0$. Set $\zeta=t-t_0$.

* If $h=-p\le-1$, then $S\sim -c^2\zeta^{1-2p}/(2p-1)$ by differentiation. Now $x'$ extends with a simple zero at $t_0$, so $x-x_0$ has order two for a finite $x_0$. The right side of (6) has pole order $2p+1$, impossible for the composition of a meromorphic density with this quadratic germ.
* If $h\ge2$, then $S(t_0)>1$ is finite. Write $d=2h-1\ge3$. In any fixed sector of bounded argument on the local covering, (6) gives
  $$
   x(t)=a\zeta^{-d}(1+o(1)),\qquad \rho(x(t))=a_1\zeta^{4h}(1+o(1)),\qquad aa_1\ne0.
  $$
  A logarithm in the primitive is allowed since it is lower order. Choose a slit so that two consecutive roots of $a\zeta^{-d}=R$ for large positive real $R$ lie strictly inside the argument interval. The equation $x(t)=R$ has solutions asymptotic to both roots. Indeed scale $\zeta=R^{-1/d}v$ and apply Rouché's theorem on small disjoint circles around the two simple limiting roots of $av^{-d}=1$. The ratio of the two predicted values for $\rho(R)$ tends to $\exp(2\pi i\,4h/d)$ or its inverse. This differs from one since $4h=2d+2$. Both values are finite and nonzero and must agree. This excludes the second case even for a density with an essential singularity at infinity.

### 6.2 Mass coordinate

Suppose instead $q$ is meromorphic on the plane. Then $q(S)=S/(tb^4)$ continues wherever $S$ is finite along the positive ray. If $h\ge2$, $S-S(t_0)$ has order $2h+1$ and the right side has pole order $4h$, which is not divisible by $2h+1$. Thus $h=-p\le-1$ in each orientation. In the first orientation, just **after** $t_0$ the continued $S$ takes all sufficiently large negative values. The equation for $q(S)$ gives $q(s)<0$ at all these values. This uses continuation around the pole in a punctured disk where $S$ is finite. In the other orientation the input is $q(1-s)$. Just **before** its first pole its mass takes all sufficiently large positive values and $q(1-s)>0$ there. This contradicts the first sign on the same negative half-line. This proves items 1 and 2.
## 7. A separate obstruction from two meromorphic mass maps

Under item 3, §4 gives mass maps $S_1,S_2$ meromorphic on the plane with meromorphic square derivatives. This section uses just those properties, the endpoint data and the travel identity. Put $M(z)=S_1(z^2)$ and $N(w)=S_2(w^2)$. Along the physical arc,
$$
 M(z)+N(w)=1,\qquad
 \left(\frac{dw}{dz}\right)^2=\frac{M(z)}{1-M(z)} . \tag{7}
$$
Indeed the two half-travel coordinates have derivatives with respect to first mass $\frac12\sqrt{q(s)/s}$ and $-\frac12\sqrt{q(s)/(1-s)}$. Starting in the open arc, the second equation in (7) continues $w$ along any finite path avoiding poles and preimages of zero and one of $M$, by taking a square root and a primitive. Along each continued branch the first identity persists since $N$ is globally meromorphic. The excluded set is discrete, so this reaches a slit neighborhood of any one of the exceptional points. The same argument works with the roles exchanged.

**Zeros.** Any zero of $M$ away from zero has odd order $h$, because its derivative is $2z b_1(z^2)^2$. Then $w$ tends to a finite $w_0$ and $w-w_0$ has leading exponent $1+h/2$. Since $N(w_0)=1$, the order of $N-1$ there must be $2h/(h+2)$. The only possible positive integer is one, requiring $h=2$. Thus $M$ has no zero except zero, and likewise for $N$.

**Simple preimages of one.** At such a point $z_0$ of $M$, $w$ has a finite limit, necessarily zero. Invert in the local square-root coordinate to obtain an analytic germ $z(w)$. The derivative satisfies $z'(w)^2=N(w)/(1-N(w))$ with $N(w)=w^2+O(w^4)$. There are only two choices of analytic derivative. The physical germ starting at $+1$ and its negative starting at $-1$ realize both. Thus our germ differs from one of those by a translation. By (7) that translation is a period of $M$, using the open mapping theorem and meromorphic continuation. No nonzero period is possible by the unique zero. Consequently $S_1$ has only one simple preimage of one, at 1. The same holds for $S_2$.

**Higher multiplicities.** If $M-1$ has order $h>1$ at $z_0$, it is odd. On the cover $z=z_0+\xi^2$ the derivative $dw/d\xi$ has leading power $1-h$ times a unit analytic in $\xi^2$. There is no residue. Hence $w$ has a pole of order $h-2$. As $N(w)=1-M$ vanishes to order $2h$ on this cover, $N$ tends to zero at infinity. Indeed the pole maps a punctured neighborhood onto a neighborhood of infinity with local inverse branches tending to the pole. Thus $N$ is rational and has zero order $2h/(h-2)$ at infinity. This is an even integer since $N$ is even, which for odd $h\ge3$ forces $h=3$ and the order is six.

It follows that $S_2(t)=t/P(t)$ with a real polynomial of degree four and $P(0)=1$. Its only finite zero is the simple zero at the origin, and $S_2'(0)=1$. From the simple-preimage conclusion and odd multiplicities,
$$
 P(t)-t=C(t-1)(t-a)^3 .
$$
The remaining root $a$ is real. Evaluating at zero gives $Ca^3=1$. Since $P(1)=1$ and $S_2'(1)=1$, we have $P'(1)=0$. Differentiating the factorization at one gives $C(1-a)^3=P'(1)-1=-1$. Division now yields $((1-a)/a)^3=-1$, forcing $1-a=-a$ over the reals. This contradiction completes the argument, and the other direction is symmetric. I thank u9lyfish for the [sign correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/15509#issuecomment-8233683266).

**Conclusion via the coordinate change.** Poles of $M$ are regular points of $M/(1-M)$ with value $-1$. The double zero at the origin also permits an analytic square root there. Thus the only possible branching of the primitive $w$ comes from $\pm1$. At each, on every incoming branch, the limit is zero by the unique zero of $N$. A loop changes $w$ to $-w$, with no additive constant, because the local expansion consists of odd powers of the square root. Loops around the two points generate the fundamental group of the twice-punctured plane. Hence $w^2$ is single valued and extends to an entire function of $z$. Near $z=0$ the physical $w$ has value one and odd derivative by (7), so $w^2$ is even. Write $w^2=W(z^2)$ with $W$ entire. Reversing roles gives an entire inverse, since both compositions equal the identity on the physical interval. Consequently $W$ is affine by the classification of entire bijections. Its endpoint values give $W(t)=1-t$. Substitution in (7) forces $M(z)=z^2$ on the physical arc. Formula (1) gives $q=1$, proving item 3.

## 8. Scope and checks

Real analyticity on a neighborhood alone yields (3) and the first real singularity for any counterexample. The proof of §7 uses continuation into the whole complex plane. A fixed exponential rate supplies a parabolic domain and does not justify this step. The physical and mass-coordinate tests in §6 use single valuedness outside the original interval. None of those three extra conditions has been deduced for all inputs in PC-91469.

The accompanying [exact checks](check.py) exercise the kernel recurrence, its coefficient estimate, the diagonal and inversion identities in a finite power-series model, and the order arithmetic. The analytic steps, including the continuation and the unrestricted-order arguments, are in the proof.

### Sources

* Zhang and Cui, [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14292) and [proof](https://github.com/DelicateNorman/two-hanging-spectra/blob/39e5c228cacd36ef7781bd2c934699d5c0bdab1d/proof.pdf), especially Theorem B and the finite Gram formulas. The normalization in (4) uses $b(0)=b(1)=1$.
* zqxie77, [proof for the local crossing result](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91469/submission/proof.md).
* Kostenko, Sakhnovich and Teschl, [Inverse eigenvalue problems for perturbed spherical Schrödinger operators](https://arxiv.org/abs/1004.4175), Theorem 2.8 for background on norming data. The triangular kernel derivation above works directly in the coordinate $t$ with tip normalization.
* Standard Bessel formulas in [DLMF §10.17](https://dlmf.nist.gov/10.17) and [§10.22](https://dlmf.nist.gov/10.22). For the trace-class conventions see F. Bornemann, [On the numerical evaluation of Fredholm determinants](https://arxiv.org/abs/0804.2543), §3.
