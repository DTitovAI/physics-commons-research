# A time interval independent of viscosity

All spatial integrals use probability measure. The physical domain is the three-torus of period $2\pi$ in each coordinate. Write $x=(x_1,x_2)$, $\zeta=Nz$, $N\ge1$ an integer, $1\le\kappa\le4$, and $\nu=\kappa/N^2$. Take the unforced incompressible Navier–Stokes equations with physical velocity
$$
 u(x,z,t)=V(x,Nz,t),\qquad V=(U,N^{-1} W),\qquad
 \nabla_x\cdot U+\partial_\zeta W=0.
$$
Profiles have period $2\pi$ in $\zeta$. This is a restriction on initial data. All convolution products stay on the same sublattice. The strong solution obtained below also determines every physical Leray–Hopf solution, with no symmetry restriction on competitors.

A subscript $h\in\mathbb Z^2$ denotes a horizontal Fourier coefficient, a bar the vertical average, and a vertical norm uses the full physical components of the vector unless otherwise indicated. Write $d_h=1+|h|$. For profiles $F$ use $U^F$ for the first two components and $W^F=NF_3$. The pathwise assumption on the initial law is solenoidality and
$$
 {\cal B}(V_0)=\sum_h e^{2|h|}\left(
  \sqrt{d_h}\|(V_0)_h\|_2+
  |\overline{W^{V_0}_h}|/\sqrt{d_h}\right)\le B . \tag{1}
$$
No vertical derivative or uniform vertical tail decay is required. The slowly varying vertical mean velocity must be small in physical units. For any solenoidal profile,
$$
 \|W^F_h\|_\infty\le|\overline{W^F_h}|+2\pi |h|\|U^F_h\|_2 . \tag{2}
$$
Indeed its weak vertical derivative is $-ih\cdot U^F_h$. The vertical mean need not vanish.

The heat operator $S(t)$ has symbol $e^{-(\nu |h|^2+\kappa n^2)t}$. Let $P$ be orthogonal projection perpendicular to $(h,Nn)$ acting on **physical** components, with identity at zero. Put
$$
 L(A,F)=(U^A\cdot\nabla_x+W^A\partial_\zeta)F,\qquad
 Q(A,F)(t)=-\int_0^t S(t-s)P L(A,F)(s)\,ds .
$$
This retains the full pressure. At $n=0$ the vertical component of $P$ is unchanged. Consequently the rescaled mean of the projected forcing for one input pair $p+q=h$ is exactly
$$
 N\,\overline{(P L(A_p,F_q))_3}
   = ih\cdot\overline{U^A_p W^F_q} . \tag{3}
$$
Horizontal exponentials are implicit here. This follows by integration by parts using solenoidality of $A$.

## 1. A strong bound

For $0<T\le1$ let $\rho(t)=2-\sqrt{t/T}$. Define
$$
 a_h(F)=\sup_{0<t\le T} e^{\rho(t)|h|}
 \left(\sqrt{d_h}\|F_h(t)\|_2+\sqrt t\|\partial_\zeta F_h(t)\|_2+
 \frac{|\overline{W^F_h(t)}|}{\sqrt{d_h}}\right),\qquad X(F)=\sum_h a_h(F).
$$
One can start with measurable profiles using essential suprema and use their continuous representatives for positive times after convolution. We prove
$$
 X(S(\cdot)V_0)\le2B,\qquad X(Q(A,F))\le256\sqrt T\, X(A)X(F). \tag{4}
$$
The linear estimate uses $\|\partial_\zeta S(t)P\|_{2\to2}\le t^{-1/2}$ at each $h$. Suppress the weight $e^{-\rho(s)|p|}a_p(A)$ on each input at time $s$. Then $\|A_p\|_2\le1/\sqrt{d_p}$, $\|\partial_\zeta A_p\|_2\le1/\sqrt{s}$, $\|A_p\|_\infty\le8/\sqrt{s}$ by the fundamental theorem of calculus, and $\|W^A_p\|_\infty\le8\sqrt{d_p}$ by (2).

For $m=|p|+|q|$ and $d=1+m$, the raw forcing is at most $16\sqrt d/\sqrt s$ in vertical $L^2$. Indeed the horizontal part costs at most $8|q|/\sqrt{s d_q}$ and the vertical part at most $8\sqrt{d_p/s}$. The separate output mean in (3), divided by $\sqrt{d_h}$, costs at most $8d$. The residual exponential weight is bounded by
$$
 E(t,s)=\exp[-m(\sqrt t-\sqrt s)/\sqrt T].
$$
The inequalities needed are
$$
 d\int_0^t E(t,s)\frac{ds}{\sqrt s}\le4\sqrt T,\qquad
 \sqrt{dt}\int_0^t E(t,s)\frac{ds}{\sqrt{s(t-s)}}\le6\sqrt T. \tag{5}
$$
For $m=0$ they follow by integration. Otherwise $m\ge1$, $d\le2m$. Put $r=\sqrt{t/T}$ and $y=\sqrt{s/T}$. The first bound uses $\int_0^r e^{-m(r-y)}dy\le1/m$. In the second use $r^2-y^2\ge r(r-y)$ and $\int_0^\infty e^{-mv}v^{-1/2}dv=\sqrt{\pi/m}$. This gives $2\sqrt{\pi d r/m}\sqrt T$. Applying (5) to the three output terms gives a sum bounded by $(64+96+32)\sqrt T$ per input pair before restoring $a_p a_q$. Summation proves (4).

## 2. The error estimate retaining a full heat time

Set $\eta(t)=\rho(t)-1/2\ge1/2$ and define
$$
 f_h(D,t)=e^{\eta(t)|h|}\left(\|D_h(t)\|_2+
                |\overline{W^D_h(t)}|/d_h\right),\qquad
 Y(D)=\sum_h\left(\int_0^T f_h(D,s)\,ds+\sup_{0<t\le T}t f_h(D,t)\right).
$$
In particular $Y(D)\le2T X(D)$. With $C=4096$ each order separately satisfies
$$
 Y(Q(D,A)),\quad Y(Q(A,D))\ \le C\sqrt T\,Y(D)X(A). \tag{6}
$$

Here is the verification. For $D_p,A_q$ suppress $f_p(D,s)a_q(A)$ and the corresponding exponentials. Then $\|D_p\|_2\le1$, $\|W^D_p\|_\infty\le8d_p$. Use $\tau=t-s$ and keep the product of both input weights throughout. The multiplier $e^{\eta(t)|h|-\eta(s)|p|-\rho(s)|q|}$ is bounded by $E(t,s)$ even when the two large horizontal modes cancel. The integrand of either bilinear expression in the output density is at most
$$
 64 E(t,s)\left(\frac d{\sqrt t}+\frac{\sqrt d}{\sqrt{t-s}}\right)
 =64K(t,s). \tag{7}
$$

* The separate mean term (3) divided by $d_h$ is bounded by $8d$ in either order.
* If $s\ge t/2$ and $D$ advects $A$, the raw two terms cost at most $8|q|/\sqrt s+8d_p/\sqrt s$. If $A$ advects $D$, use divergence form. The horizontal derivative costs at most $8|h|/\sqrt s$ and the vertical derivative on the heat kernel costs at most $8\sqrt{d_q}/\sqrt\tau$.
* If $s<t/2$, write **both** orders in divergence form. A horizontal derivative costs at most $2|h|\tau^{-1/4}$, since the product is in vertical $L^1$ and the projected heat operator maps it to $L^2$ with norm at most $2\tau^{-1/4}$. Indeed the square of that norm is bounded by $\sum_{n\in\mathbb Z}e^{-2\tau n^2}\le1+\sqrt{\pi/(2\tau)}$. A vertical derivative costs at most $8d/\sqrt\tau$ using (2) on the advecting field. Here $\tau>t/2$.

For clarity, the conservative vertical flux of $A$ advecting $D$ is $W^A D$ and that in the other order is $W^D A$. No extra factor of $N$ occurs in the vertical derivative in these coordinates. Commutation with the projection is used only after forming the products.

The three kernel bounds are
$$
 \sup_s\int_s^T K(t,s)\,dt\le10\sqrt T,\qquad
 \sup_t\int_{t/2}^t K(t,s)\,ds\le10\sqrt T,\qquad
 \sup_{s<t/2} tK(t,s)\le16\sqrt T. \tag{8}
$$
For the first term of $K$, change variables to $\sqrt{t/T}$ in the forward integral. In the backward integral use $1/\sqrt t\le1/\sqrt s$ and (5). Each gives at most $4\sqrt T$. For the second term use $E\le e^{-m\tau/(2T)}$ and integrate $\tau^{-1/2}$, with $m=0$ treated directly. For the last bound take $r=\sqrt{t/T}$, so $tK\le (1+\sqrt2)d r e^{-mr/4}\sqrt T$, and $d r e^{-mr/4}\le4$ (use $r\le1$ and $1+mr/4\le e^{mr/4}$).

For the integral in $Y$ interchange the order of integration. For its weighted supremum use the last bound in (8) on early input and $t\le2s$ on late input. Thus $64(10+16+20)<4096$ suffices. Summation gives (6). These estimates allow repeated, indirect feedback of the omitted tail. A bound on its direct quadratic stress alone would not establish (6).

## 3. Solution and physical uniqueness

Take
$$
 b=8 C B\sqrt T\le1/2. \tag{9}
$$
Let $V_1=S(t)V_0$ and $V_j=\sum_{\ell=1}^{j-1}Q(V_\ell,V_{j-\ell})$. Then
$$
 X(V_j)\le2B\,b^{j-1},\qquad X(V)\le4B,\qquad
 X\left(V-\sum_{j=1}^J V_j\right)\le4B b^J. \tag{10}
$$
Indeed every binary tree has $j$ leaves and $j-1$ internal vertices. The number of ordered trees is the Catalan number at most $4^{j-1}$. Apply (4) with the larger $C$. Absolute convergence gives the mild equation and the usual contraction estimate gives uniqueness in the ball. Pressure is precisely the gradient removed by the physical projection.

At any fixed $N$, horizontal derivatives of arbitrary finite order on a narrower analytic strip cost finite constants. The forcing is summable in horizontal modes in vertical $L^2$ with bound $O(B^2/\sqrt s)$ on such a strip by Section 1. This gives continuity into physical $L^2$ down to zero. The heat energy estimate and Minkowski's inequality give $L^2_t H^1$ for fixed positive $\nu$ by treating each forcing impulse as initial data. The vertical $L^2$ to $L^\infty$ heat estimate for one derivative costs $O(\tau^{-3/4})$, by Cauchy–Schwarz and summing $n^2e^{-2\tau n^2}$. Without a derivative it costs $O(\tau^{-1/4})$. Thus $\|\nabla_{\rm phys}u\|_\infty$ is integrable in time for each $N$, including at zero. Physical factors depending on $N$ in this last uniqueness argument do not enter (4) or (6).

For example, on any interval away from zero the solution has bounded $H^1$ norm and is the usual strong solution by parabolic regularity. The energy identity passes to zero by continuity. For a Leray–Hopf competitor, the relative energy inequality from almost every positive start time bounds the squared difference by its starting value times $\exp(2\int\|\nabla_{\rm phys}u\|_\infty)$. Let those start times decrease to zero, using the common strong initial trace. This proves the assertion also for competitors with arbitrary physical Fourier support.
