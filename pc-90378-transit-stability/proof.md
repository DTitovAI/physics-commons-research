# One-band transit data admit no uniform positive power

Denis Titov · Independent researcher · [PC-90378](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90378)

**Claim.** The answer is no. For every sufficiently large integer $N$ there are admissible pairs, depending on $N$ and $h\downarrow0$, with
$$
 c_N h^{11}\le |K^+\triangle K^-|\le C_N h^{11},\qquad
 \|L_{K^+}-L_{K^-}\|_\infty\le C_N h^{10+N}.
 \tag{1}
$$
Thus even a very small fixed positive exponent fails. The [expansion](expansion.md) and [transport argument](transport.md) below are integral parts of the proof.

Xinglang Zhang and Zhiqing Cui's [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3350) and [note](https://github.com/DelicateNorman/single-transit-stability/blob/1df1f421639c185d60bf8db6693782c6248c53bc/proof.md) give the contact coordinates and a four-arc obstruction above exponent $4/7$. Here the two brightness terms cancel **against each other**. A small change to the common geometry makes the reduced equation have a rapidly decaying null function and a right inverse on rapidly decaying data. Using opposite displacements around that common geometry also excludes a zero frequency at every finite order of the nonlinear calculation.

## 1. Geometry with room in all the bounds

For a contact body $D$, use exactly the positive branch $\Phi(u,v)=((u+v)/2,\sqrt{1-(v-u)^2/4})$ and write
$$
 w(u,v)=\frac{v-u}{4\sqrt{1-(v-u)^2/4}},\qquad
 L_{\Phi(D)}(T)=\int_D w\,{\bf1}_{u\le T\le v}
    (1+\sqrt{(T-u)(v-T)})\,du\,dv .
 \tag{2}
$$
The Jacobian $w$ is smooth and bounded above and below by positive constants on the given rectangle. Indices $s,\tau$ independently take the values $+1,-1$. Set
$$
 R=1/40,\quad a=R/\sqrt2,\quad \kappa=4,\quad
 \zeta(x)=-\frac{\kappa}{8a^2}(x^2-a^2)^2 .
$$
Shear the disk of radius $R$ about $(-0.8,0.8)$ vertically by $\zeta(u+0.8)$. On $[-R,R]$ we have $|\zeta|\le\kappa a^2/8$, $|\zeta'|\le0.05$, $|\zeta''|\le10$. The inverse shear of the prescribed inner disk stays strictly inside the original disk and the whole new body lies strictly in $Q$. Parameterizing the original circle by arc length, its new speed lies in $[.95,1.05]$. The signed determinant of velocity and acceleration changes from 40 by at most 10, because the shear has determinant one and its second derivative contributes $\zeta''(u+0.8)(u')^3$. Thus curvature is strictly between 20 and 80. The simple closed curve is strictly convex.

Use four disjoint arcs, parameterized near $x=a$ by
$$
 U_s(x)=-0.8+sx,\qquad Y_\tau(x)=0.8+\tau\sqrt{R^2-x^2}+\zeta(x).
$$
The horizontal coordinate on arc $(s,\tau)$ is $U_s$. Define $q_\tau=-\tau Y_\tau'$. Then
$$
 q_\tau(a)=1,\qquad q_\tau'(a)=Q_0+\tau\kappa,\qquad Q_0=2\sqrt2/R .
 \tag{3}
$$
Choose a small fixed interval $I$ about $a$ where $q_\tau$ are bounded below by a positive constant, the two $U_s(I)$ are disjoint and the two $Y_\tau(I)$ are disjoint. Fix real smooth cutoffs $\chi,\chi_0$ supported inside $I$, with $\chi=1$ near $a$ and $\chi_0=1$ on a neighborhood of the support of $\chi$.

Put $r_{s\tau}=\sqrt{1.6+(\tau-s)a}$ and
$$
 D_* = 2\sqrt{\pi/8}\,(r_{-+}-r_{+-})>0,\qquad
 c_{++}=-D_*,\qquad c_{s\tau}=0\ \text{otherwise}.
$$
For each small $h>0$ first make a common change to the four heights, then opposite changes for the two bodies:
$$
 H_{s\tau}=Y_\tau+h^3 c_{s\tau}\chi_0,\qquad
 v^\pm_{s\tau}=H_{s\tau}\pm h^M f_{s\tau},\qquad
 f_{s\tau}=\frac{\tau A_{s\tau}}{2w(U_s,H_{s\tau})},\qquad M=10.
 \tag{4}
$$
All other points of the boundary stay fixed. The common $h^3$ change is essential even though it contributes no strip by itself.

## 2. Functions on the arcs

Write $X=(x-a)/h$. For any fixed target order we use **finite** sums
$$
 A(x;h)=\chi(x)\sum_{j\ge0}\sum_{k\ {\rm odd}}
 h^j e^{ik(x-a)/h^2} A_{j,k}(X).
 \tag{5}
$$
The coefficients are four-component Schwartz functions on the real line, meaning that they and all their derivatives decay faster than any inverse power. Negative harmonics are complex conjugates of positive ones. At order zero the only positive harmonic is $k=1$ and
$$
 A_{0,1}(X)_{s\tau}=s\tau G(X),\qquad G(0)=1 .
$$
The function $G$ will be a complex Gaussian. The $m$-th derivative in $x$ of (5) is $O(h^{-2m})$. In particular the total changes to the original curve tend to zero in $C^2$. Simplicity, the curvature bounds, convexity and both inclusions persist. This also follows directly by representing the modified pieces as upper and lower graphs with a fixed gap. Dependence of constants on the finite truncation is harmless.

The area difference is the sum of the absolute strip areas weighted by $w$. It is comparable to $h^M\sum_{s,\tau}\int_I |A_{s\tau}|\,dx$. The upper bound in (1) follows by scaling. For a lower bound take just one strip. Its amplitude is uniformly bounded and its squared integral divided by $h$ tends to $2\int_{\mathbb R}|G|^2\,dX>0$ by oscillatory averaging of the cross term with frequency $2/h$ in $X$. The higher terms contribute $o(1)$ to this scaled integral. This gives the other area bound.

## 3. Controlling the whole light curve

Let $F=L_{K^+}-L_{K^-}$, where $K^\pm=\Phi(D^\pm)$. We control two pairs of outputs
$$
 R_s(x)=h^{-M}F'(U_s(x)),\qquad
 C_\tau(x)=-h^{-M}q_\tau(x)F'(Y_\tau(x)),\qquad x\in I.
 \tag{6}
$$
In [expansion.md](expansion.md) we show that these four functions have uniform finite-order expansions in the same harmonics and scaled variable as (5), with no zero mode. Off the four windows $h^{-M}F'$ is smaller than any prescribed power. This includes the common interval of full overlap. In [transport.md](transport.md) we construct the coefficients successively so that (6) is $O(h^N)$ for each prescribed $N$. Those two arguments work with derivatives of (2) for the actual signed strips.

Since $q_\tau$ is bounded below, $\|F'\|_\infty\le C_N h^{M+N}$. The curves vanish outside a common fixed interval $[-.85,.85]$. Integrating from before first contact proves (1) with absolute calibration unchanged. For any proposed $\alpha>0$ take $N$ with $\alpha(10+N)>11$ and then tend to zero in $h$. Alternatively choose $N=12j$ and $h_j$ small enough that $0<d_j<1/j$ and $\epsilon_j\le d_j^j/j$ for each $j$. This proves the stated negative answer without asserting an exact degeneracy or contradicting noiseless uniqueness.
