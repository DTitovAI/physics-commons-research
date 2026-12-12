# A fixed-order prediction for arbitrary finite times in an angular family

Denis Titov (DTitovAI), independent researcher · PC-714 · 12 December 2026 · Developed with OpenAI Codex

## 1. What is determined

Set $a=q=1/2$. For $\gamma\in[0,1]$ write $\kappa=\sqrt{1-\gamma^2}$, $d=(\kappa,0,\gamma)$. In an orthonormal frame take the initial field
$$
 b_\gamma(x,y,z)=a\big(\cos(qz+\phi),\,\cos(\kappa x+\gamma z+\theta),\,0\big).
$$
Draw $\gamma$ from an arbitrary unknown probability measure $\lambda$. Independently use two uniform phases and a Haar orthogonal transformation of the frame, rotating both argument and velocity. The laws are homogeneous and isotropic. These fields have strict slack in the [initial hypotheses](window.md). The squared velocity, gradient and Hessian bounds are $2a^2$, $a^2(1+q^2)$ and $a^2(1+q^4)$. For the gradient seminorm use the geometric mean of twice its supremum and the Hessian bound.

**Theorem 3.** In this family the initial one-point velocity distribution and all joint velocity moments through order three are independent of $\lambda$. The complete initial fourth-order moment functions determine $\lambda$. Consequently the two-point tensor, spectrum and nonlinear transfer admit an exact prediction in this family for every finite time, uniformly approximable for smooth spectral tests by using finitely many such fourth-order measurements. The bounded-time velocity expansions below have tails uniform for $0<\nu\le1$. No spatial mixing is assumed here. The [mixing version](packets.md) has an additional approximation parameter.

Let $W$ weight radial wave numbers with $0\le W\le1$, $W(1)=1$, $W=0$ outside $4/5\le |k|^2\le6/5$. One choice is
$$
 W(k)=\big[1-25(|k|^2-1)^2\big]_+^8,\qquad s_+=\max(s,0).
$$
The indicator of this band also works for the numerical contrasts. Write $E_W$ for the weighted energy. Define the net outward nonlinear transfer
$$
 F_W(t)=E_W(0)-E_W(t)-2\nu\int_0^t E_{|k|^2 W}(s)\,ds .
$$
An inward contribution has negative sign. The initial weighted energy is $a^2/4=1/16$, half the initial total energy. For $0<\nu\le10^{-6}$ and $T=4.8096$ we show
$$
 F_W(T)/E_W(0)=0 \quad(\gamma=1),\qquad
 F_W(T)/E_W(0)>0.99998\quad(\gamma=0).
$$
Thus every rule using the common data through order three, even with the full local velocity distribution, makes a worst-case error above **49.999 percentage points of initial band energy**. Fourth order is the first sufficient moment order for prediction throughout this family. This is a conclusion about an observable, initial class and time. It is not a claim that a fixed order suffices under the much broader hypotheses of Theorem 1.

The flow reduction is classical. See [Bardos and Titi](https://arxiv.org/abs/0906.2029), [Bardos, Titi and Wiedemann](https://arxiv.org/abs/1208.2352), and for a related periodic shear problem [Jimenez-Urias and Haine](https://arxiv.org/abs/2101.05406). The point here is to identify exactly which initial spatial statistics recover the unknown angular mixture and to quantify the prediction gap, perturbation stability and localized version. My [issue 638](https://github.com/OpenRSI-Foundation/physics-commons/issues/638) also obtained a large separation, for different inputs and an unbounded amplitude construction.

## 2. Recovery from fourth order

The independent phases kill cross terms in the two-point tensor and all odd joint moments. Each individual wave has a uniformly random direction and a uniformly random transverse polarization given that direction. Its covariance depends only on frequency modulus and amplitude. At one point the two component values before rotation are independent scaled cosines. This proves the stated matches.

Split the initial field into its two frequencies, with $b_q=(1+\Delta)b/(1-q^2)$ and $b_1=b-b_q$. For integer $m\ge1$ and an ordered derivative index $J$ of length $m$, form the statistic
$$
 M_m=\mathbb E\sum_{i,j=1}^3
 \left(\sum_{|J|=m}\partial_J (b_q)_i\,\partial_J (b_1)_j\right)^2 .
$$
The sum over $J$ includes all $3^m$ ordered choices. This uses only the initial fourth-order spatial tensor by differentiation in its separate arguments and evaluation at equal positions. Each operation is valid by the uniform bounds on all derivatives in this family. Contraction of the two wave vectors before squaring gives
$$
 M_m=(a^4/4)q^{2m}\int_0^1\gamma^{2m}\,d\lambda .
$$
The phase square averages each give $1/2$. On $[0,1]$ these moments determine the law by polynomial approximation in $\gamma^2$. When the law is concentrated at one unknown inclination, the one scalar $M_1=\gamma^2/256$ suffices, giving 0 and $1/256$ at the two extremes. An arbitrary mixture can require the entire sequence. High spatial derivatives are not low-cost measurements. At finite order they can be replaced by finite differences with controlled error since frequencies are bounded by one.

## 3. Evolution and a closed prediction procedure

The first component remains $a e^{-\nu q^2 t}\cos(qz+\phi)$, the third vanishes and the second is
$$
 a\operatorname{Re}\left(e^{i(\kappa x+\gamma z+\theta)}
       \sum_{n\in\mathbb Z} c_n(t)e^{in(qz+\phi)}\right).
$$
The pressure gradient vanishes identically. The advecting first component is independent of $x$ and the entire flow is independent of $y$. Substitution gives
$$
 c_n'=-\nu r_n^2 c_n-i\kappa(a/2)e^{-\nu q^2t}(c_{n-1}+c_{n+1}),\quad
 c_n(0)={\bf1}_{n=0},\qquad r_n^2=1+2nq\gamma+n^2q^2 .
$$
Use the integral equation with diagonal heat propagation. At interaction order $j$ the sum of absolute coefficients is bounded by $(a\kappa t)^j/j!$ and the support has $|n|\le j$. Indeed the sum of the two absolute step weights is at most $a\kappa$. The remaining norm after order $m$ is at most
$$
 \frac{(aT)^{m+1}}{(m+1)!}\frac1{1-aT/(m+2)}\qquad(m+2>aT).
$$
For $j$ spatial derivatives multiply each term of the tail by at most $(1+q\,\text{order})^j$. This remains summable on any bounded interval, also for time derivatives by the equation. These bounds prove classical solvability here without an assumption on general three-dimensional regularity.

Per angle the radial energy consists of mass $a^2e^{-2\nu q^2t}/4$ at $q$ and masses $a^2|c_n|^2/4$ at $r_n$, with coinciding masses added. The instantaneous nonlinear input at $r_n$ is $(a^2/2)\operatorname{Re}[\bar c_n(c_n'+\nu r_n^2c_n)]$. All plane wave pairings here use the random phases, so coincidences in radial frequency do not introduce additional cross terms. The tensor at arbitrary spatial and time separations follows by pairing the displayed waves with matching phase indices and averaging over the frame. Finally integrate these known functions against $\lambda$. At $\gamma=1$ only the initial mode of the second component survives. No zero wave number of nonzero amplitude arises.

For a prescribed continuous radial test with effective modulus (including $W$ above), a finite prediction at any tolerance follows directly. Truncate the series using the tail bound, integrate the finite ordered time simplices with an error bound and approximate the resulting function $g(\gamma^2)$ by Bernstein polynomials of degree $N$. Its approximation error is bounded by
$\omega_g(\eta)+2\|g\|_\infty/(4N\eta^2)$
for any $0<\eta\le1$, by the binomial variance. One obtains a modulus for the finite sums using $|\sqrt s-\sqrt t|\le\sqrt{|s-t|}$, the bounded frequency range and the elementary heat factors. Integrate the polynomial via $M_1,\ldots,M_N$. For an exact sharp cut the full recovered law determines the result. No uniform finite-query claim is made at a jump.

## 4. A long-time quantitative separation

At $\gamma=1$ the input is zero. At $\gamma=0$ the only mode in the band is $n=0$, since $1+q^2=1.25>1.2$. To estimate its amplitude let $f(t,\xi)=\sum_n c_n(t)e^{in\xi}$ and compare with $f_*(t,\xi)=\exp(-iat\cos\xi)$. The exact equation at this angle is
$$
 f_t=\nu q^2 f_{\xi\xi}-\nu f-i a e^{-\nu q^2t}\cos\xi\, f .
$$
The evolution is a contraction in supremum norm by the modulus maximum principle. The residual of $f_*$ gives
$$
 \|f(T)-f_*(T)\|_\infty\le\nu\left[T+q^2(aT^2+a^2T^3/3)\right].
$$
Indeed $|f_*''|\le at+a^2t^2$ in the spatial variable and $1-e^{-\nu q^2t}\le\nu q^2t$. The mean of $f_*$ is
$J_0(aT)=\sum_{j\ge0}(-1)^j((aT)^2/4)^j/(j!)^2$
by integration of the exponential. At $aT=2.4048$ terms through $j=12$ and the alternating tail give $0<J_0<0.000014$. Thus $|c_0(T)|<0.00003$. The second component's total energy never increases by skew advection. The normalized weighted viscous loss is at most $2\nu T(6/5)$. Adding the squared amplitude proves the bound. The near-zero of this particular return amplitude was selected deliberately. There is no irreversible loss theorem for all later times.

## 5. Arbitrary rough additional modes

On a compatible periodic box at $\gamma=0$ add any solenoidal $h$ with frequencies $|k|>2$ and normalized spatial $\|h\|_2\le0.01a$. This is a budget of $10^{-4}$ of the initial core energy. Take **any** unforced Leray–Hopf solution $u$ of this perturbed problem. No derivative or peak bound on $h$ is imposed. Let $v$ denote the ideal solution just computed. Its normalized spatial norm at zero is $a$.

For $w=u-v$, the relative energy inequality, obtained by testing the weak equation against $v$ and subtracting the strong energy identity, gives
$$
 \|w(t)\|_2\le\|h\|_2\exp\int_0^t\|\operatorname{sym}\nabla v(s)\|_{\infty,\mathrm{op}}\,ds .
$$
This uses only the energy inequality from zero. The modulus principle gives $|f|\le1$, $|\partial_\xi f|\le at$ by differentiating the scalar equation. The gradient has nonzero entries only at positions $(1,3),(2,1),(2,3)$. The strain has trace zero. Its operator norm is bounded by
$$
 a\sqrt{(1+q^2(1+(at)^2))/3}.
$$
Integration by 512 right-endpoint panels and an exponential upper bound give amplification below 6.15 by $T$. The initial weighted energy is unchanged. At $T$, by the weighted triangle inequality, the remaining fraction is at most $(0.00003+0.01\sqrt2\,6.15)^2$. The weighted viscous integral divided by the initial band energy is at most $2\nu T(6/5)\,2(1+10^{-4})$ by the full energy bound and initial orthogonality. The finite band energy identity holds mode by mode for Leray–Hopf paths. Therefore even with these extra modes
$$
 F_W(T)/E_W(0)>0.992 .
$$
This is a statement about net nonlinear export from the band. It does not track the destination of all exported energy or exclude dissipation elsewhere. This rough-data estimate is for the periodic example. The separate [localized construction](packets.md) starts smoothly.
