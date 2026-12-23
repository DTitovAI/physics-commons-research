# A short-time obstruction for the step-controlled harmonic oscillator

## 1. Result

**Theorem.** In [PC-90549](https://openrsi.foundation/openrsi-physics/commons/p/PC-090549/), for every
$$
                    \pi<T<3\pi/2
$$
there is an $\epsilon_0(T)>0$ for which arbitrarily close physical unit targets in $Y$ are unreachable with real $\|u\|_{L^2(0,T)}\le\epsilon_0$. In fact their excited coordinates alone are unreachable. Thus the answer to the universal question in the card is **no**. The single endpoint $T=3\pi/2$ is outside this argument.

We use $H=-\partial_x^2+x^2$, the normalized real Hermite basis with positive leading polynomial coefficients, the initial ground state, and multiplication $M$ by $\mathbf1_{[\pi,\infty)}$. The norm in the question is $\sum |z_j/b_j|^2$ under a square root, where $b_j=M_{j0}$. Section 5 of [Boussaïd and Duca](https://arxiv.org/abs/2504.16641) discusses the linear moment problem. [Qian and Yu, #4838](https://github.com/OpenRSI-Foundation/physics-commons/issues/4838) give the intermediate space estimate and a resonance obstruction to regularity. Their [#5400](https://github.com/OpenRSI-Foundation/physics-commons/issues/5400) proves the positive result above $3\pi/2$ and uses a half-circle Fourier kernel for a mixed derivative. We use that kernel in a different limit, retaining the propagation to all orders, uniformly over a small control ball. Neither loss of regularity nor the failure of a particular right inverse would suffice for the theorem.

Put $h=\pi/2$, $a=T-\pi$, $I=(a,h)$. The interval $I$ is essential. A packet centered at $s\in I$ sees precisely the two input times $s,s+h$ modulo $h$. At high frequencies it sees two phase factors from the step. Their degeneracy depends on the unknown control. We use a mesh of carrier phases to test all possible degeneracies with one target, then a separate test in case the resonant shift vanishes throughout $I$.

## 2. Estimates uniform in the control

Write $w_j=(j+1)^{3/4}$, $P(t)=e^{itH}\psi(t)$ and $x_j(t)=w_jP_j(t)$. Thus in coordinates
$$
 x_j(t)=\delta_{j0}-i\int_0^t u(s)\sum_{k\ge0}
       (w_j/w_k) M_{jk}e^{2i(j-k)s}x_k(s)\,ds.                    \tag{1}
$$
Here and below the $\ell^2$ assertions about this equation concern the integrated expression.

The needed elementary input, also used by #4838 and #5400, is
$$
 2(j-k)M_{jk}=\phi'_j(\pi)\phi_k(\pi)-\phi_j(\pi)\phi'_k(\pi),\qquad
 b_j=\frac{\phi_0(\pi)\phi_{j-1}(\pi)}{\sqrt{2j}}\quad(j>0).
$$
These follow by integrating the two eigenvalue equations and using $\phi'_j=\sqrt{2j}\phi_{j-1}-x\phi_j$. No $b_j$ vanishes by transcendence of $\pi$ and the integer Hermite polynomials, and $b_0>0$. On $[0,\pi]$,
$$
 \phi_j(q)=c(j+1)^{-1/4}
 \{\cos(\sqrt{2j+1}\,q-j\pi/2)+O((j+1)^{-1/2})\},
 \qquad c=2^{1/4}/\sqrt\pi .
$$
Indeed at zero $\phi_{2k}(0)=(-1)^k\pi^{-1/4}\sqrt{(2k)!}/(2^k k!)$ and odd values vanish. Use Stirling and the lowering identity for initial derivatives. In the free sine-cosine formula with frequency $\sqrt{2j+1}$ the additional integral has kernel $\sin(\sqrt{2j+1}(q-r))r^2/\sqrt{2j+1}$ for $0\le r\le q$. Its supremum norm as an operator is $O(j^{-1/2})$, giving the expansion. In particular $|\phi'_j(\pi)|\le C(j+1)^{1/4}$.

With $p=j+1,q=k+1$, the weighted entries obey
$$
 \left|(w_j/w_k)M_{jk}\right|\le
 \begin{cases}
 C/(1+|j-k|),&1/2\le p/q\le2,\\
 C/q,&\text{otherwise}.
 \end{cases}                                                     \tag{2}
$$
Indeed the off-diagonal numerator after weighting is bounded by $C(p/q+\sqrt{p/q})$. For the integrated operator in (1) the norm on $C([0,T],\ell^2)$ is at most $C_T\|u\|_2$. To see this, keep the three neighboring dyadic block diagonals in $p,q$ first. Each paired block has bounded norm since $M$ is a contraction and the weight ratios on the rectangles are bounded. Use time integration and Cauchy–Schwarz. On the remaining blocks use the second bound in (2). For fixed $k$, Fourier Bessel on finitely many intervals of length $\pi$, with zero extension, bounds the output norm by $C_T q^{-1}\|u x_k\|_2$. Sum by Cauchy–Schwarz using $\sum q^{-2}<\infty$. Restricting to short time intervals gives continuity. This proves the estimate of #4838 directly.

Restrict henceforth to $\|u\|_2\le\epsilon_0$ so the integrated operator has norm below $1/2$ and $\|u\|_1<1/2$ uniformly. Solving (1) by a convergent series gives the physical mild solution by uniqueness, with
$$
 \sup_t\|x(t)-e_0\|_2\le C_T\epsilon_0,\qquad
 f(s)=\sum_{k\ge0}\phi_k(\pi)e^{-2iks}P_k(s)
       =\phi_0(\pi)+O_T(\epsilon_0).
$$
Here $e_0$ is the ground coordinate. The $f$ form an equicontinuous family. Indeed their tails from $k>R$ are uniformly $O(R^{-1/2})$ by (2)'s weight estimates, and each finite set of $P_k$ is equicontinuous by the unweighted equation and $\|M\|\le1$. We will also use $g(s)=u(s)f(s)$, uniformly bounded in $L^2$. No uniform continuity of $u$ is assumed.

## 3. A moving-window limit with no time smoothness assumption

Let the carrier $J$ tend to infinity through multiples of four. Set
$$
 \theta=\theta_J=\pi\sqrt{2J-1}-(J-1)\pi/2,\qquad c_0=c/\sqrt2 .
$$
For every fixed integer $r$, uniformly over the control ball and final times $0\le t\le T$,
$$
 x_{J+r}(t)= y_r(t)+o(1),                                        \tag{3}
$$
where
$$
 y_r(t)=\frac{-ic_0}{2}\int_0^t g(s)e^{2i(J+r)s}
 \sum_{\eta=\pm1}e^{i\eta(\theta-r\pi/2)}
 \exp\!\left[-i\int_s^t u(v)\,{\bf1}_{\{\cos(2(v-s)+\eta\pi/2)>0\}}\,dv\right]ds .
                                                                    \tag{4}
$$
The right side depends on $J$ as well. Only fixed finite windows are asserted at this stage.

To prove (3), extend $X_r=x_{J+r}$ by zeros to all $r\in\mathbb Z$. At each fixed $r$ the following two limits describe the row of (1).
* For fixed $k\ge0$, $w_{J+r} M_{J+r,k}=c_0\cos(\theta-r\pi/2)\phi_k(\pi)+o(1)$ by the Wronskian and lowering formula.
* For fixed $\ell$ and $k=J+r-\ell$, the weighted entry tends to $m_\ell=\sin(\ell\pi/2)/(\pi\ell)$ for $\ell\ne0$, and $m_0=1/2$. In the off-diagonal Wronskian the two angles differ by $-\ell\pi/2+o(1)$ and the coefficient is $c^2/\sqrt2=1/\pi$. For the diagonal use parity and $\int_0^\pi\phi_j^2=O(j^{-1/2})$.

Outside $k\le R$ and $|J+r-k|\le R$ the row has $\ell^2$ norm at most $C/\sqrt R$ by (2). The two limit rows have the same tail estimate. Taking $J$ large at fixed $R$ first therefore yields
$$
 X_r(t)=D_r(t)-i\int_0^t u(v)(K(v)X(v))_r\,dv+E_r(t),
 \quad D_r(t)=-ic_0\cos(\theta-r\pi/2)\int_0^t g(s)e^{2i(J+r)s}ds,
$$
where $K(v)_{r,k}=m_{r-k}e^{2i(r-k)v}$ and $\sup_{u,t}|E_r(t)|\to0$ for each $r$. The initial ground entry at $r=-J$ is included in $E$. Also $\sup_{J,u,t}\|E(t)\|_2<\infty$, since $D$ is bounded by Bessel and $K(v)$ is a contraction. Indeed under the Fourier transform $\widehat x(q)=\sum_r x_r e^{-2irq}$ on the circle of length $\pi$, it is multiplication by ${\bf1}_{\{\cos(2(v-q))>0\}}$.

Formula (4) solves the equation with $E$ deleted. Here are details to justify the propagator for the nonsquare-summable instantaneous waves. Each integrand wave has coefficients $e^{2ir(s-\eta\pi/4)}$, i.e. a point at $q=s-\eta\pi/4$ with the circle measure normalized. Integrating in $s$ sends any $L^2(0,T)$ density to a translated folded $L^2$ density by summing the finitely many preimages, with the constant for normalized measure. Its coefficients are exactly the integrals of the waves. Thus (4) is uniformly bounded in $\ell^2$. Expanding each scalar exponential as one minus the integral of $i u(v)$ times the indicator times the propagator up to $v$, and interchanging $s,v$, gives $y=D-i\int uKy$. This follows on densities by the change of variable above, or by pairing with trigonometric polynomials and Fubini. Indicator endpoints have measure zero. The time-integrated equation gives continuity.

Finally, on uniformly bounded $\ell^2$-valued families the map $Z\mapsto-i\int uKZ$ preserves uniform convergence of each fixed coordinate to zero. Truncate the convolution row to finitely many entries and bound the remaining $\ell^2$ tail uniformly in time. Its operator norm on bounded time paths is below $1/2$. Applying the Neumann series to $E$ proves (3). This is where arbitrary control-dependent high-frequency tails are allowed.

## 4. Two rows of packet measurements

Fix $s_0\in I$. Given $K\ge1$ and a carrier $J$ well above $2K$, define on any sequence $x$ the two linear measurements
$$
 E=\frac1{\sqrt{2K+1}}\sum_{p=-K}^K(-1)^p e^{-4ips_0}x_{J+2p},
 \qquad
 O=\frac1{\sqrt{2K+1}}\sum_{p=-K}^K(-1)^p e^{-2i(2p+1)s_0}x_{J+2p+1}.
$$
They have disjoint supports and norm one. Put $V=(E+iO,E-iO)^t$. For $s\in I$ let
$$
 A(s)=\int_s^{s+h} u,\qquad B(s)=\int_{s+h}^T u .
$$
They have uniform $1/2$-Hölder bounds. Set $A=A(s_0)$ and $B=B(s_0)$. Define
$$
 D_K(w)=(2K+1)^{-1/2}\sum_{p=-K}^K e^{4ipw},\qquad
 U_j=\int_I D_K(s-s_0)e^{2iJs} u(s+jh)\,ds\quad (j=0,1).
$$
The $U_j$ are uniformly bounded since $\int_0^h |D_K|^2=h$. For the endpoint of every allowed control,
$$
 V=-ic_0\left[
 f(s_0)U_0\binom{e^{i\theta-iB}}{e^{-i\theta-iA}}+
 f(s_0+h)U_1\binom{e^{-i\theta-iB}}{e^{i\theta}}\right]+o(1).      \tag{5}
$$
Here for any prescribed error $\eta_0>0$ one may first fix $K$ sufficiently large and **then** take any sufficiently large $J$ divisible by four, uniformly over the controls.

Indeed (3) replaces the finitely many coordinates for the fixed $K$. In (4) the factors $(-1)^p$ cancel and the sums produce $D_K(s-s_0)$. Off any fixed neighborhoods of $s_0+h\mathbb Z$ this kernel tends uniformly to zero by the geometric sum formula, with bounded $L^2$ norm on $[0,T]$. The only centers present are $s_0$ and $s_0+h$. For $s\in I$, the two future integrals for $\eta=+1,-1$ are respectively $B(s),A(s)$, since the positive ray sees $\sin(2(v-s))<0$ and the negative ray sees the opposite. For $s+h$ they are $0,B(s)$. The carrier has $e^{2iJh}=1$. The additional odd factor at the second center changes sign since $e^{2ih}=-1$. At the first center $E+iO$ selects the positive ray, at the second the negative ray. This gives (5). Replacing the slowly varying factors, including the residual odd factor $e^{2i(s-s_0)}$ in folded coordinates, by their central values incurs arbitrarily small error by uniform equicontinuity and Cauchy–Schwarz. The control itself and the carrier exponential remain inside the integrals.

For later use write $c_1,c_2$ for the two columns in (5), excluding $f,U$ and $-ic_0$. Then
$$
 \det(c_1,c_2)=e^{-iB}(e^{2i\theta}-e^{-2i\theta-iA}).               \tag{6}
$$
Set $v_*=(i,-i)^t$. Decrease $\epsilon_0>0$ once so that uniformly
$$
 |\det(c_1,v_*)|\ge 1\quad (|\theta|\le 1/8),\qquad
 |\det(f(s_0)c_1+f(s_0+h)c_2,v_*)|\ge\phi_0(\pi)
       \quad (|\theta-\pi/4|\le 1/16).
                                                                    \tag{7}
$$
Angles are taken modulo $2\pi$. These follow by continuity from $A=B=0$, $f=\phi_0(\pi)>0$, where the moduli are $2|\cos\theta|$ and $4\phi_0(\pi)|\cos\theta|$. Also require $|A|/4<1/16$.

## 5. A single direction excluded for the entire small ball

The angles $\theta_J$ with $J=4m$ enter every open arc arbitrarily late. Indeed modulo $2\pi$ they are $\pi\sqrt{8m-1}+\pi/2$, increasing without bound before reduction with increments tending to zero. Hence we may prescribe an arbitrarily accurate phase after the bandwidth has been fixed. On a fixed finite odd window, as $J\to\infty$,
$$
 w_{J+2p+1}b_{J+2p+1}
    =c_0\phi_0(\pi)(-1)^p\sin\theta_J+o(1).                        \tag{8}
$$
In particular any compact phase set avoiding multiples of $\pi$ gives a strictly positive lower bound in modulus, common to all its packets by making each individual carrier sufficiently large.

A packet is a vector in the weighted coordinates $x$ supported on the odd measurement rows. Its entries there are $e_p=(-1)^p e^{2i(2p+1)s_0}/\sqrt{2K+1}$. It has norm one and gives $V=v_*$. An amplitude $\lambda$ multiplies both by $\lambda$. We arrange all packets below on disjoint **whole** windows $[J-2K,J+2K+1]$ above zero. All selections are countable. Enumerate the individual requirements in a sequence, taking the next carrier beyond all previous windows. No measurement sees any other packet.

Take a countable dense set in $I$. For each of those centers $s_0$ and each integer $m\ge 32$ use one family as follows. At every scale $\delta=2^{-k}$, $k\ge 2$, choose a $\delta$-net in
$$
        [-1/16,-1/m]\ \cup\ [1/m,1/16]
$$
with at most $C/\delta$ points in that set. At each point place a packet, choosing $K,J$ to have (5) error at most $\delta$, phase error at most $\min(\delta,1/(2m))$, and (8) bounded below in modulus by $c_0\phi_0(\pi)\sin(1/(2m))/2$. Its amplitude before family scaling is $\delta^{3/4}$. Thus the squared cost in $Y$ of the physical excited coefficients $x_j/w_j$ is bounded per family by a finite constant times $\sum_k\delta^{1/2}$. Multiply each family by a fixed positive number $\lambda_l$ small enough that its $Y$ norm is at most $2^{-l}$ for a numbering $l=1,2,\ldots$. The bounds just given allow these choices in advance.

Add one more family at a single fixed interior center, one packet per scale with the same amplitude $\delta^{3/4}$, phase within $\min(1/16,\delta)$ of $\pi/4$, error at most $\delta$ in (5), and a common positive bound in (8). Write $x^*$ for the sum of all the weighted packets. Then $z^*_j=x^*_j/w_j$ for $j>0$ is in $Y$ on the excited coordinates.

Suppose a permitted control reaches the excited weighted coordinates $t_* x^*$ for some fixed $t_*>0$.

* If $A(s)$ is nonzero anywhere on $I$, choose a dense-set center where it is nonzero and $m$ large enough that $-A/4$ is in the mesh domain. For each scale use a packet whose phase is within $2\delta$ of $-A/4$. By (6) the column determinant is $O(\delta)$. Taking the determinant of (5) against $c_1$, and using the bounded $U_1$ and $f$, gives $|\det(c_1,V)|=O(\delta)$. On the target, (7) gives a lower bound $t_*\lambda_l\delta^{3/4}$ for the same quantity. This is impossible at arbitrarily small scales.
* Otherwise $A(s)=0$ throughout $I$. Differentiation of the absolutely continuous integral gives $u(s+h)=u(s)$ almost everywhere there. Hence $U_1=U_0$ **exactly**. Use the extra family. Take the determinant against $f(s_0)c_1+f(s_0+h)c_2$. Equation (5) gives $O(\delta)$ while the target gives at least $t_*\phi_0(\pi)\delta^{3/4}$ by (7). This too is impossible.

Thus no such control exists. The argument selected tests after seeing a putative control, but **every test was included in the same target**. For small $t_*>0$ complete the interaction target by the real positive ground coefficient $\sqrt{1-t_*^2\sum_{j>0}|z^*_j|^2}$ and apply $e^{-iHT}$. This preserves both the physical and the weighted norms. The resulting unit targets tend to $e^{-iT}\phi_0$ in $Y$ because $b_0>0$. This proves the theorem.

## Scope

This answers the quantifiers of [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3871). It does not decide the critical time, global controllability, or obstructions for large controls. The construction uses infinitely many excited modes. The finite diagnostics accompanying the proof do not establish the uniform limits.
