# An exact rectangle bound for a passive permittivity

## 1. Statement

Take real time-domain response, the convention $e^{-i\omega t}$, and a scalar passive causal permittivity with the high-frequency limit in PC-3608. Write

$$
 a=\omega_1^2,\qquad b=\omega_2^2,\qquad D=\varepsilon_0-\varepsilon_m>0,\qquad
 X=\frac{a+b}{b-a},\qquad M=\frac{2ab}{b-a}.
$$

For $0<k<1$ put
$$
 e=\int_0^k\sqrt{\frac{k^2-u^2}{1-u^2}}\,du,\qquad
 h=\int_k^1\sqrt{\frac{u^2-k^2}{1-u^2}}\,du,\qquad
 d=e+\int_1^X\sqrt{\frac{u^2-k^2}{u^2-1}}\,du,\qquad C=D/d .
$$

**Claim.** For every cap $0<A<D/\sqrt{X^2-1}$ take the unique $k$ with $Ch=A$. Then

$$
 \boxed{E(A)=Ce.}
$$

At squared frequency $t\in[a,b]$ let $s=X-M/t$. The optimum in-band loss is
$$
 \boxed{\operatorname{Im}\varepsilon_*(\sqrt t)
 = C\int_{\max(k,|s|)}^1\sqrt{\frac{u^2-k^2}{1-u^2}}\,du.}
$$

It reaches the cap on $[M/(X+k), M/(X-k)]$ in **squared** frequency. On the two outer portions the real error equals $-Ce$ and $+Ce$, respectively. The cap and error bounds include both endpoints. The minimizing analytic response is unique when a lossless pole at zero is allowed. Section 6 also gives an approximating sequence without the pole at zero.

## 2. The positive spectral measure

Use the upper half-plane $\mathbb H$. In the standard passive convention $w\varepsilon(w)$ is Herglotz there. Passivity of the polarization separately also suffices. This is the positive-real transfer condition for work against the time derivative of the displacement, after rotation to frequency. See [Welters, Avniel and Johnson, Appendix B](https://arxiv.org/abs/1405.0238). Reality gives $H(-\bar w)=-\overline{H(w)}$ for $H(w)=w\varepsilon(w)$. In the Herglotz representation of $H$, the linear term has slope $\varepsilon_0$ by the high-frequency limit on the imaginary axis. Uniqueness gives zero real constant and even positive measure $\nu$ in the representation with kernel $1/(v-w)-v/(1+v^2)$. Pairing $v,-v$ gives the averaged kernel $w/(v^2-w^2)$, also correct at zero. With $\mu$ the image of $\nu$ under squaring, this yields

$$
 F(z)=\varepsilon(\sqrt z)-\varepsilon_m
 = D+\int_{[0,\infty)}\frac{d\mu(t)}{t-z},
 \qquad \int\frac{d\mu(t)}{1+t}<\infty. \tag{1}
$$

Here the square root off the positive ray has positive imaginary part. Conversely the measure in (1) gives the passive oscillator representation, with the high-frequency limit in particular for the compactly supported measures constructed below. See also [Cassier and Milton, Theorems 6 and 9](https://arxiv.org/abs/1610.08592) for the Stieltjes framework. We need no absolute continuity or finite total mass in the lower bound. On $x<0$, $F(x)\ge D$, $F'(x)\ge0$ and $F(-\infty)=D$ by dominated convergence. Unless constant, $F$ maps $\mathbb H$ into $\mathbb H$. The prescribed box on $[a,b]$ holds for its upper boundary limits. Almost-everywhere bounds suffice for the converse estimate.

## 3. Exterior of a rectangular obstruction

Let $f=f_k$ be a primitive in $\mathbb H$ with $f(1)=e$ and
$$
 f'(s)=\frac{\sqrt{s-k}\sqrt{s+k}}{\sqrt{s-1}\sqrt{s+1}}.
$$
Each factor uses arguments in $(0,\pi)$ before taking the root. The four singularities or zeros are integrable. On successive real intervals cut at $-1,-k,k,1$ the derivative points right, up, right, down, right. Integrating shows that the four images are $-e,-e+ih,e+ih,e$. The map is symmetric, $f(-\bar s)=-\overline{f(s)}$. At infinity $f'=1+O(s^{-2})$, so $f=s+O(1/s)$ since the constant term is both real (right ray) and purely imaginary (symmetry).

Thus $f$ maps $\mathbb H$ conformally onto $\mathbb H$ with the attached closed rectangle $[-e,e]+i[0,h]$ removed. Indeed the real trace is a simple polygonal detour on the boundary. Close it by the image of a large upper semicircle, which is uniformly within $O(1/R)$ of that semicircle. The winding number about a fixed point off the trace is one in the indicated region and zero outside for large $R$. The argument principle applies by moving the boundary slightly inside, using uniform continuity on compact portions of the closure. Interior points cannot map onto the trace by openness. This proves both the asserted range and injectivity.

We have $f(X)=d$. As $k$ increases, $e$ strictly increases, $h$ strictly decreases, and the integral from 1 to $X$ strictly decreases. Also
$$
 f(X)= X-\int_X^\infty (f'(u)-1)\,du
$$
strictly increases. Consequently $Ch$ strictly decreases and $Ce=D e/d$ strictly increases. The integrals are continuous up to the endpoints by domination. At $k=0$ the map becomes $\sqrt{s-1}\sqrt{s+1}$ with $e=0,h=1$. At $k=1$ it becomes $s$ with $e=1,h=0$. This proves the unique choice of parameter and recovers $E(0)=D/X$ and $A_*=D/\sqrt{X^2-1}$ as endpoint limits.

## 4. A bound that does not assume the unknown response avoids the box

Here is the key comparison. Suppose $F$ takes its band values in a box of real half-width **strictly below** $ce$ and height **strictly below** $ch$, where $c>0$ and $D>ce$. A constant $F$ is impossible. Let $K=c([-e,e]+i[0,h])$ and set
$$
 u_{[l,r]}(z)=\frac{1}{\pi}\int_l^r\frac{\operatorname{Im} z}{|t-z|^2}\,dt.
$$
Outside $K$ in $\mathbb H$ put $U(w)=u_{[-1,1]}(f^{-1}(w/c))$, and extend $U$ by 1 in $K\cap\mathbb H$. It is continuous in $\mathbb H$, harmonic off the sides and equal to its global maximum on them. In particular $V=U\circ F$ is superharmonic by the local mean inequality, also at points mapping to the sides. It lies between 0 and 1. Its boundary limit is 1 almost everywhere in the band, including when $F$ approaches the real base strictly between the two corners. Thus
$$
 V(z)\ \ge\ u_{[a,b]}(z).
$$
For example, map the disk to $\mathbb H$ with center at $z$, apply the mean inequality on concentric circles and use Fatou's lemma. The boundary arc mapped onto the band has normalized length $u_{[a,b]}(z)$. The strict margins avoid any assumption at the bottom corners.

On $x<0$ define $S(x)=f^{-1}(F(x)/c)>1$ using the right exterior ray. This branch extends holomorphically near each such $x$. Both sides of the comparison vanish there. Taking their inward normal derivatives (divide by the height and pass to zero) gives
$$
 \frac{2 S'(x)}{S(x)^2-1}\ \ge\ \frac{1}{a-x}-\frac{1}{b-x}.
 \tag{2}
$$
The factor $\pi$ cancels. The left primitive is $\log((S-1)/(S+1))$, the right primitive $\log((b-x)/(a-x))$. Put $Y=f^{-1}(D/c)>1$. Integrate from $-\infty$ to $0^-$, using $S(-\infty)=Y$ and the upper bound zero for the left primitive. Then
$$
 \log(b/a)\le \log\frac{Y+1}{Y-1},\qquad Y\le X,\qquad c f(X)\ge D .
 \tag{3}
$$

Fix now the prescribed $A=Ch$. If an admissible error were strictly below $Ce$, take a slightly smaller $k'$ so its optimal-scale width still exceeds that error while its height strictly exceeds $A$. Reduce that new scale slightly below $D/f_{k'}(X)$, retaining both strict margins. This violates (3) for $k'$. The same argument by continuity excludes any improvement at the lossless endpoint and excludes zero error below $A_*$. This proof never applies the inverse map through the interior of the obstruction.

## 5. Equality and uniqueness

Define
$$
 F_*(z)=C f(X-M/z),\qquad \varepsilon_*(w)=\varepsilon_m+F_*(w^2).
$$
The real Möbius automorphism of $\mathbb H$ sends $a,b$ to $-1,1$, sends $0$ to infinity and sends infinity to $X$. Use reflection for the lower half of the $z$ plane. The resulting function is analytic across the real axis outside $[a,b]$ and 0. It tends to $D$ at infinity and has principal part $-CM/z$ at 0. It has continuous finite boundary values on each lip of the band, with at worst square-root behavior at the endpoints. The trace computed in Section 3 is precisely the spectrum in Section 1. Cauchy's formula around the slit, after removing the pole and constant, gives (1) with
$$
 d\mu(t)=CM\,d\delta_0(t)+\pi^{-1}\mathbf 1_{[a,b]}(t)\operatorname{Im}F_*(t+i0)\,dt .
$$
This is positive. The two bounds are attained pointwise and the prescribed high-frequency limit holds.

If any response attains the bounds, use (2) with the same $k$ and scales $c>C$ tending down to $C$, keeping $ce<D$. The derivatives on the negative ray converge pointwise, so (2) holds at $C$. Now $Y=X$, and the two integrals must be equal by (3). The nonnegative continuous difference of the integrands vanishes identically. Integration up to $x<0$ gives
$$
 \frac{S(x)-1}{S(x)+1}=\frac{a}{b}\frac{b-x}{a-x},\qquad S(x)=X-M/x .
$$
Analytic continuation from the negative ray proves uniqueness.

## 6. Regular approximants

For $0<A<A_*$ one may first use the smaller cap $A'<A$. In the extremal construction for $A'$ replace the argument $w^2$ of $F_*$ by $w^2+i\eta w$ with $\eta>0$. Each kernel $1/(t-w^2-i\eta w)$ is a damped passive oscillator. The convergence on the closed positive band is uniform as $\eta\downarrow0$ by continuity up to the upper lip. If a finite static response is desired, first move the atom at 0 to a small $t_0\in(0,a)$, a uniformly small change on the band. Then damp. Choose errors smaller than the slack in the cap and take $A'\uparrow A$. This also permits finite positive quadrature of the damped integral at each fixed damping, by uniform continuity on the compact product of spectral support and band. The limit value of the minimax error is unchanged.
