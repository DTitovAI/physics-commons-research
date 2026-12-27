# A local preparation for the Vlasov–Maxwell–BLTP limit

Denis Titov · PC-8113

## 1. Statement

Use $c=1$ and absorb field-source constants in the densities. Allow any fixed finite number of species with positive masses $m_a$, charges $q_a$ and velocities $v_a=p/(m_a^2+|p|^2)^{1/2}$. Set
$$
 (\rho,j)=\sum_a q_a\int_{\mathbb R^3} (1,v_a)f_a\,dp,\qquad
 F_a(U)=q_a(E+v_a\times B),\qquad U=(E,B).
$$
Write $\Box=\partial_t^2-\Delta_x$. The equations on the whole space are
$$
 (\partial_t+v_a\cdot\nabla_x+F_a(U)\cdot\nabla_p)f_a=0,
\quad (D,H)=(1+\ell^2\Box)U,
\tag{1}
$$
$$
 D_t=\operatorname{curl}H-j,\quad \operatorname{div}D=\rho,\quad
 B_t=-\operatorname{curl}E,\quad \operatorname{div}B=0.
\tag{2}
$$
For $\ell=0$ these are relativistic Vlasov–Maxwell. Denote its solution by $(f^*,U^*)$.

**Theorem.** Take arbitrary smooth nonnegative compactly supported initial particle densities $f^0_a$ and smooth Maxwell data $(E^0,B^0)$ in all spatial Sobolev spaces of nonnegative integer order, with $\operatorname{div}E^0=\rho^0$ and $\operatorname{div}B^0=0$. The superscript $0$ means initial evaluation. For every $0<\ell\le1$ take the same particles and the following four BLTP data
$$
 B(0)=B^0,\quad D(0)=E^0,\quad E(0)=E^0,\qquad
 E_t(0)=\operatorname{curl}B^0-j^0. \tag{3}
$$
Then a common $T>0$ exists with unique smooth solutions in the Sobolev class below. For each fixed integer $k\ge0$,
$$
 \sup_{0\le t\le T}\left(
 \|f-f^*\|_{H^k_{x,p}}+\|U-U^*\|_{H^k_x}
 +\|(D,H)-U^*\|_{H^k_x}\right)\le C_{k,T}\ell^2. \tag{4}
$$
We sum component and species norms. The particle supports stay in one compact set. Moreover (4) holds, for sufficiently small $\ell$, on **any** fixed closed time interval starting at zero on which the classical Maxwell solution stays smooth with bounded momentum support and bounded Sobolev norms. No smallness, total neutrality or frequency cutoff is imposed. Section 5 gives data for which the uniform rate in (4) is optimal for (3).

This addresses the continuum preparation and limit in [Elskens and Kiessling, §5.1, (5.1)](https://arxiv.org/abs/1910.11951) and [Kiessling, discussion following (47)](https://link.springer.com/content/pdf/10.1007/s10714-026-03590-7.pdf). The separate derivation from point charges, radiation reaction, uniform convergence on infinite times and rough-data limits lie outside the theorem.

## 2. The initial jet and an exact split

Let $M=(D,H)$ and $R=M-U$, with the subscripts $E,B$ labelling the two slots. Continuity $\rho_t+\operatorname{div} j=0$ follows by integration because $\operatorname{div}_p F_a=0$ (the velocity is a gradient). The vacuum law commutes with Faraday and divergence. Thus $M$ solves the ordinary Maxwell system with current $j$ **from the actual particles**. In particular
$$
 \Box M=S,\qquad S=(-\nabla\rho-j_t,\operatorname{curl}j).
$$
Let $A=(\ell^{-2}-\Delta)^{1/2}$ acting componentwise. The system to solve is transport with $U=M-R$, Maxwell for $M$, and
$$
 R_{tt}+A^2R=S. \tag{5}
$$
The source contains no unknown time derivative once we use
$$
 (j_t)_i=\sum_a q_a\int\big(-v_{a,i}v_a\cdot\nabla_x f_a
             + f_a (D_p v_a F_a)_i\big)\,dp . \tag{6}
$$
Since $B_{tt}(0)=-\operatorname{curl}E_t(0)$, necessarily $\Box B(0)=\operatorname{curl}j^0$. Therefore the split data are
$$
 M(0)=(E^0,B^0+\ell^2\operatorname{curl}j^0),\quad
 R(0)=(0,\ell^2\operatorname{curl}j^0),\quad
 R_t(0)=(\ell^2\operatorname{curl}\operatorname{curl}j^0,0).
 \tag{7}
$$
Conversely the two divergence constraints on $M$ propagate by continuity. From (5) we have $\Box U=\ell^{-2}R$, giving the required vacuum law. The defect $Z=\partial_t R_B+\operatorname{curl} R_E$ solves (5) with zero source because $\partial_t S_B+\operatorname{curl} S_E=0$. Its value at zero vanishes. Its derivative there is
$$
 \operatorname{curl}j^0-(1-\ell^2\Delta)\operatorname{curl}j^0
    +\ell^2\operatorname{curl}\operatorname{curl}\operatorname{curl}j^0=0.
$$
Hence $Z=0$, giving Faraday for $U$ and thus the magnetic constraint. Subtracting (7) and using Maxwell's time derivative recovers all four data (3). This also proves uniqueness in the original variables from uniqueness in the split variables.

## 3. Estimates with a common lifespan

Here are details to make the derivative count and uniformity explicit. Write $|f|_r$ for the sum of $H^r(\mathbb R^6)$ norms and $\|Y\|_r$ for spatial $H^r$ norms. Fix $s\ge 9$. On a momentum ball of radius $P$, integration in momentum takes $H^r_{x,p}$ boundedly into $H^r_x$ for all the smooth weights occurring here, by Cauchy–Schwarz. For products with $f$, fields can be multiplied by a smooth momentum cutoff equal to one on a neighborhood of the ball. This device in the estimates leaves (1) unchanged. Equation (6) gives
$$
 \|S\|_{s-1}\le C_P(1+\|U\|_{s-1})|f|_s.
$$
The propagators of Maxwell and (5) give
$$
 \|M(t)\|_s\le\|M(0)\|_s+C_P\int_0^t |f|_s\,dr,
$$
$$
 \|AR(t)\|_{s-1}+\|R_t(t)\|_{s-1}
 \le 2\left(\|AR(0)\|_{s-1}+\|R_t(0)\|_{s-1}
       +\int_0^t\|S\|_{s-1}\,dr\right). \tag{8}
$$
Use Euclidean component norms in the free energies. The Maxwell curl block is skew-adjoint, and the massive block acts by a rotation on $(AR,R_t)$. The initial right side is uniformly bounded since $A$ has symbol at most $\ell^{-1}+|\xi|$ and the extra data in (7) carry $\ell^2$. Also $\|R\|_s\le\|AR\|_{s-1}$.

For transport, integration by parts of the undifferentiated transport operator gives zero. Leibniz expansion of the commutators gives
$$
 \frac{d}{dt}|f|_s\le C_{P,s}(1+\|U\|_s)|f|_s.
$$
Indeed the velocity-only terms use bounded derivatives of $v_a$. For the force the usual product estimate for the differentiated commutator uses $\|\nabla_{x,p} F_a\|_\infty |f_a|_s$ and the cut-off $H^s_{x,p}$ force norm times $\|\nabla_{x,p} f_a\|_\infty$. These follow also by interpolating the intermediate Leibniz terms between one derivative in $L^\infty$ and $s$ in $L^2$. The embeddings used hold since $s>1+6/2$. The momentum radius increases by at most $C\int_0^t\|U\|_\infty dr$, and speed is at most one.

For clarity, iterate by freezing the preceding force in the transport equation, solving Maxwell with the preceding current, and (5) with (6) and all entries from the preceding iterate. All iterates start at (7) and $f^0$. Start with the time-constant initial values in the right sides. Fix $P$ one larger than the initial radius. The bounds above give a common ball for the four norms $|f|_s,\|M\|_s,\|AR\|_{s-1},\|R_t\|_{s-1}$ by taking a bound larger than four times the sum of the uniform initial bounds plus one, then $T$ small. Shrinking $T$ also keeps the support inside $P$.

In these four norms each lowered by one derivative the successive differences contract. The forced transport difference has extra term $\delta F\cdot\nabla_p f$ bounded in $H^{s-1}_{x,p}$ by $C\|\delta U\|_{s-1}$ on this ball. The differences of (6) and of the other sources in $H^{s-2}_x$ are bounded by $C(|\delta f|_{s-1}+\|\delta U\|_{s-1})$. Thus the next sup difference is bounded by $CT e^{CT}$ times the preceding one. No constraint is needed during iteration. The strong limit solves the system, retains the top bounds by weak compactness, and the same estimates imply uniqueness. Norm continuity at top order follows from the linear energy evolutions with the limiting coefficients and sources, or by doing the construction one order higher.

Higher regularity persists on this interval. In fact, if the momentum radius, $|f|_6$ and $\|U\|_6$ are bounded, for any $r\ge 9$ the right sides of the transport commutator estimate and the $S$ estimate at order $r-1$ are bounded by $C_{P,r,\mathrm{low}}(|f|_r+\|U\|_r)$. This follows from the same two endpoint products, using $H^6(\mathbb R^6)\subset W^{1,\infty}$. The Maxwell source is linear. Gronwall in (8) and transport gives a bound on the order-$r$ ball. For the iterates the same bound follows by summing the Volterra series, since the order-$r$ terms from the previous iterate are integrated in time and the current ones have a common low-order coefficient. Restarting at a positive time uses the current norms in (8). This supplies the claimed smoothness and continuation criterion. The argument with $R=0$ and $M(0)=(E^0,B^0)$ constructs the Maxwell solution too.

## 4. The limit without a filter

On a bounded order-$s$ ball, $\partial_t f$ is bounded in $H^{s-1}$ by (1), $U_t$ in $H^{s-1}$ by Maxwell and (8), and $\partial_t^2 f$ in $H^{s-2}$ by differentiating (1). Consequently $\|S_t\|_{s-2}$ is bounded independently of $\ell$. Exact integration by parts in the retarded solution of (5) gives
$$
\begin{split}
 R(t)={}&\cos(tA) R(0)+A^{-1}\sin(tA)R_t(0)\\
 &+A^{-2}\left[S(t)-\cos(tA)S(0)
       -\int_0^t\cos((t-r)A)S_t(r)\,dr\right].
\end{split}\tag{9}
$$
Thus $\sup_t\|R\|_{s-2}\le C_T\ell^2$ since $\|A^{-1}\|_{H^k\to H^k}\le\ell$ at **all** frequencies. For $Y=|f-f^*|_{s-2}+\|M-U^*\|_{s-2}$ the Maxwell and transport differences give
$$
 Y(t)\le C\ell^2+C\int_0^t\left(Y(r)+\|R(r)\|_{s-2}\right)dr .
$$
Here the extra transport source is $-F_a(U-U^*)\cdot\nabla_p f_a^*$ and the initial difference is (7). This proves (4) by Gronwall and the freedom to take $s$ high. In particular both the force and the derivative of the distribution in its product converge uniformly on the relevant support.

For the longer-interval assertion, fix a regular Maxwell interval and bootstrap $|f-f^*|_6+\|U-U^*\|_6\le 1$. This first gives a common momentum bound by characteristics, then uniform order-$s$ bounds throughout the bootstrap interval by the tame estimate in Section 3. Formula (9) and comparison improve the bootstrap to $C_T\ell^2<1/2$ for small $\ell$, with $s=9$ sufficient. Continuation closes the argument. Higher orders then propagate on that same interval.

## 5. Sharpness and the surviving oscillation

At fixed Sobolev order $k$ use the available bounds at higher orders. From (5) and (9), $R_{tt}=S+\Delta R-\ell^{-2} R$ is uniformly bounded. Maxwell gives the same for $M_{tt}$, and transport now gives a bound for $\partial_t^3 f$. This bounds $S_{tt}$. One more time integration in the last integral of (9) gives $O(\ell)$ there, by the primitive $-A^{-1}\sin((t-r)A)$ with respect to $r$. Replacing $A^{-2}$ by $\ell^2 I$ costs at most $\ell^4$ times the $H^{k+2}$ norm of its argument, using its Fourier symbol. Thus, uniformly in time in $H^k$,
$$
 R(t)=\ell^2\big(S(t)-\cos(tA)(S_E(0),0)\big)+O(\ell^3).
 \tag{10}
$$
Indeed the initial magnetic cosine cancels. Only the electric rapid mode generally remains at order two. This is why a pointwise expansion in powers of $\ell$ with only slow coefficients need not work.

At $t_\ell=\pi\ell$ we have $\cos(t_\ell A)h\to -h$ strongly for fixed $h$ by dominated convergence. The initial $S_E(0)$ is independent of $\ell$ by (3) and (6). Also $S(t_\ell)=S(0)+O(\ell)$, and $M_E(t_\ell)-E^*(t_\ell)=O(\ell^3)$ by integrating the electric Maxwell difference, using (4) one order higher. Hence
$$
 \ell^{-2}(E(t_\ell)-E^*(t_\ell))\longrightarrow -2S_E(0)\quad\text{in }H^k .
$$
For an explicit source take one positive species with $f^0=g(x)h(p)$, where $g$ is a smooth nonnegative radial cutoff equal to one in the unit ball and $h$ a nonzero smooth even nonnegative compactly supported function. Use $B^0=0$ and the Coulomb field of $qg\int h$ as $E^0$. The field is smooth with a $|x|^{-2}$ tail and is nonzero for $0<|x|<1$. There $\nabla\rho^0=0$ while $j_t(0)=q^2(\int h D_pv\,dp) E^0$ is nonzero by positive definiteness of $D_pv$. A small smooth change of $h$ can introduce an initial current as well. This proves sharpness for (3).

## 6. Scope and comparison

The auxiliary Maxwell/massive decomposition is the standard factorization of the BLTP operator. The claim here concerns the precise compatible four data, the uniform nonlinear evolution, the strong estimate and the lower test for those data. [Cheverry and Ibrahim (2025)](https://www.tandfonline.com/doi/abs/10.1080/03605302.2025.2486764) study well-posedness and moment propagation. The [catalogue entry](https://openrsi.foundation/openrsi-physics/commons/p/PC-008113/) describes their §4.2, Proposition 12 and Remark 13 as treating a filtered weak subsequential limit and the multiplier obstruction. This comparison uses the catalogue for those details and the publisher's abstract for the paper's scope. No result from their paper is required here. The time-domain formula (9) keeps the entire massive spectrum, including its resonant frequencies, and estimates the sourced evolution on finite intervals.
