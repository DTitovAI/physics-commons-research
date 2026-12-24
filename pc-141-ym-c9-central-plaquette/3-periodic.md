# 3. A periodic estimate uniform in both parities

On a torus of side $M$, use [section 1](1-cuts.md) for every face. We prove
$$
             v=\tfrac12+O(M^{-1/3}+b^{-1/14}). \tag{10}
$$
Only translations, Haar variation, the local curl identity and site reflection in a coordinate normal to a cut will be needed. The estimates below are on a lifted patch. Set $\epsilon=b^{-1/2}$.

## Transport and the local equations

Take a large even integer $T$ with $16(T+2)\le M$. On a patch of radius $3T$ in maximum norm transport from zero to $x$ along the straight coordinate segments, axis 1 first, then 2, 3, 4. Denote the ordered product by $g_x$. Let $F_{ij}(x)$ denote the scaled plaquette field conjugated by $g_x$. For the resulting two-form $F$, let $F^a$ denote its $B_a$ component. With scalar forward differences $\partial_i$, write $d=\sum_i e_i\wedge\partial_i$ and use the counting-measure adjoint $d^*$. Anticommutation gives $dd^*+d^*d=\mathcal L=\sum_i\partial_i^*\partial_i$ on every slot.

Every transported link $g_x U_i(x)g_{x+e_i}^\dagger$ is $I+O_{L^q}(T\epsilon)$ in this patch. Commute the final step into its coordinate segment by $O(T)$ elementary face swaps using (1), then cancel inverse steps. Comparing two paths of length $O(T)$ with the same endpoints by sorting similarly costs $O_{L^q}(T^2\epsilon)$ when the paths and swaps are inside the lift. Below we only need such paths lying within distance $2T+2$, with all swaps inside the patch.

Uniformly in the smaller patch of radius $2T$,
$$
 d F^a=O_{L^2}(T\epsilon),\qquad
 d^* F^a(e)=D_e^a+O_{L^2}(T\epsilon). \tag{11}
$$
For the first relation use (5) in each cell in its own frame (the proof of (5) used only (1)). Replacing the single-step transports of the far faces by the chosen tree transports costs $O_{L^2}(T\epsilon)$ by the link bound and Hölder.

For a positive edge $e=(x,i)$ let $V_e^a$ vary only $U_i(x)$ by left multiplication with infinitesimal generator $i g_x^\dagger B_a g_x$. Define $D_e^a=-\sqrt b\,V_e^a S$ using the action of section 1. This differentiates the original action with a variable coefficient, without differentiating a gauge-fixed density. Each incident face gives exactly the signed field component at the source vertex of the edge by cyclically starting the trace at the insertion. For inverse traversal the insertion has the negative sign. Transporting to the source via the base of the face instead changes the result by $O_{L^2}(T\epsilon)$ by at most two transported links. This gives precisely the signs of $d^*$, proving (11).

Write $p$ for the unit slot $12$ at zero and $D_{p,e}$ for the incidence coefficient of $d$ there. We have
$$
 \mathbb E[F^a_p D_e^a]= D_{p,e}+O(\epsilon). \tag{12}
$$
Indeed Haar integration by parts gives $\epsilon\,\mathbb E[V_e^a F_p^a+F_p^a\operatorname{div} V_e^a]$. The divergence is bounded independently of $T$, since the path to $x$ uses $e$ at most once. The derivative vanishes off the four edges. On them the transported links of this unit cell are $I+O_{L^q}(\epsilon)$ by bounded path length. The derivative times $\epsilon$ has leading value $D_{p,e}\operatorname{Tr}(B_a^2)$ by expanding at identity. In this calculation $g_0=I$ and the coefficient of the derivative is evaluated before varying the links. This proves (12).

## A finite averaging identity

On $\mathbb Z^4$ put $R=I-\mathcal L/16$, $p_t=R^t\delta_0$ and $G_T=16^{-1}\sum_{t=0}^{T-1} R^t$. These are lazy walk kernels, with stay probability $1/2$ and probability $1/16$ for each signed unit step. Use the lift for each convolution. For $|y|_\infty\le T/2$ define
$$
 C(y)=(F_p,F_{12}(y)),\quad
 H(y)=\sum_z p_T(z-y) C(z),\quad
 K(y)=[dd^*G_T]_{(y,12),p}.
$$
Then
$$
 C(y)=K(y)+H(y)+O(T^2\epsilon),\qquad
 K(0)=\tfrac12(1-p_T(0)). \tag{13}
$$
Apply $I-R^T=G_T(dd^*+d^*d)$ to $F^a$ and pair with $F_p^a$. The $d^*d$ term costs $O(T^2\epsilon)$ by (11), the bounded norm of the differences and the $\ell^1$ mass $T/16$ of $G_T$. For $dd^*$ use (11) and (12) and average the eight components. The diagonal slot of $dd^*$ contains two of the four scalar Laplacian summands, giving the factor $1/2$ at zero by permutation symmetry.

For any integer $n\ge1$,
$$
 p_T(0)\le C_0 T^{-2},\quad |K(-ne_1)|\le C_0 n^{-2},
 \qquad |H(-ne_1)-H(0)|\le C_0 n/\sqrt T\quad(n\le T/2). \tag{14}
$$
Here $C_0$ is an absolute constant. The multiplier $r(k)=1-\sum_i 4\sin^2(k_i/2)/16$ on $[-\pi,\pi]^4$ lies in $[0,\exp(-c|k|^2)]$. Fourier inversion bounds $p_t$ by $O((1+t)^{-2})$, and the diagonal slot of $dd^*R^t$ by $O((1+t)^{-3})$ by the extra quadratic numerator. The latter vanishes at distance $n$ for $t<n-1$. Summation proves the first two bounds. For the last, $|C(z)|\le1$ by (3). At each walk step choose a uniform axis, then stay or move on that axis with probabilities $1/2,1/4,1/4$. Conditional on the axis choices with $j$ first-axis steps, that displacement is a centered binomial with $2j$ trials of success probability $1/2$. Its unit-shift $\ell^1$ difference is twice its largest atom by unimodality, hence $O((1+j)^{-1/2})$. Averaging for $j\sim\operatorname{Bin}(T,1/4)$ gives $O(T^{-1/2})$ by splitting at $T/8$ and applying Chebyshev. Telescope the $n$ shifts.

## Both signs of the residual

First,
$$
 H(0)=\tfrac18\mathbb E\left|\sum_x p_{T/2}(x)F_{12}(x)\right|^2+O(T^2\epsilon)
       \ge -O(T^2\epsilon).
$$
In the square each pair of paths transports from $x$ to $y$ through zero. Replace it by a coordinate path starting at $x$, at cost $O(T^2\epsilon)$ in the paired expectation by the path comparison and (1). Translation invariance now gives $C(y-x)$ exactly. The difference of the independent half-walk endpoints has law $p_T$.

Second, for $n=2s+1\le T/2$ one has $C(-ne_1)\le0$. Use site reflection at $x_1=-s$. Base the positive probe at that plane, transporting to zero along axis 1. Reflection sends the path to the other side and the loop to the inverse loop based at its far time end. In temporal gauge the two time edges are identity, so its matrix is exactly the inverse of the positively oriented loop at $-ne_1$. The scaled field changes sign. The transport between the two probes is along axis 1, precisely the path in $C$. Site positivity of section 1, with $l=s+1$, gives the assertion component by component.

Choose odd $n$ comparable to $T^{1/6}$. Equations (13) and (14) now bound $H(0)$ from above by $O(T^{-1/3}+T^2\epsilon)$. At $y=0$ this gives
$$
 |v-\tfrac12|\le C_1(T^{-1/3}+T^2/\sqrt b).
$$
Choose even $T$ comparable to $\min(M/32,b^{3/14})$ for large values of this minimum. If it is bounded, (3) suffices after increasing the constant. This proves (10), without choosing a thermodynamic subsequence or assuming pressure differentiability.
