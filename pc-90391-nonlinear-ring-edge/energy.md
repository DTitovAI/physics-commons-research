# Weighted energy argument on the actual exterior

Use [the main proof](proof.md) and [the profile construction](profile.md). Integrals in space run from $X(t)$ to infinity, $f_b=f(t,X(t))$, $z=f_t$ is Eulerian and $\dot f_b=z_b+\dot X(f_x)_b$. Write
$$
 w=\eta_t,\quad f_1=w,\quad f_2=w_t,\quad p=\eta-Z,\quad \tau=1+t,
$$
$$
 A(f)=\|z\|_2^2+\|f_x\|_2^2+|f_b|^2,\qquad
 D(f)=A(f)+|z_b|^2,\qquad D_H=D(f_1)+D(f_2),\quad J_0=\|p_t\|_2^2+|(p_t)_b|^2 .
$$
The functional $D(f)$ is distinct from the coefficient $D(x)$. Work on any interval of smooth existence with
$$
 \|p\|_2^2+\tau\big(A(p)+A(f_1)+A(f_2)\big)\le\delta^2,\qquad
 \|w_x\|_\infty\le\delta,
 \tag{E1}
$$
and $X$ near 1, on the small boundary branch, with $|\eta_x|$ uniformly small. Take $\varepsilon\le\delta\ll1$ independently of the interval length.

First $|\xi|+|\dot X|+|(p_t)_b|\le C\delta\tau^{-1/2}$ by the trace formulas and (P1), so (P3) applies. The one-dimensional Sobolev inequality bounds $w,w_t$ in supremum by $C\delta\tau^{-1/2}$. Put $C_*=D+\eta_x$. The equation gives
$$
 C_*\eta_{xx}=w_t+2U w_x+(1+U')w+(U-D')\eta_x. \tag{E2}
$$
Subtract $C_*Z_{xx}$ on both sides, using $\|Z_{xx}\|_2+\|(U-D')Z_x\|_2\le C\varepsilon\tau^{-1/2}$ by the profile formulas. Thus $\|p_{xx}\|_2\le C\delta\tau^{-1/2}$, hence $\|\eta_x\|_\infty\le C\delta\tau^{-1/2}$. By (E2) also $\|\eta_{xx}\|_\infty\le C\delta$. Differentiating once in time gives
$$
 \|w_{xx}\|_2\le C(\|w_{tt}\|_2+\|w_{tx}\|_2+\|w_t\|_2+\|w_x\|_2). \tag{E3}
$$
Thus $\|w_x\|_\infty$ is controlled by the square root of the sum of the two high $A$'s. These estimates improve when the energy bounds improve.

## Boundary at the next two levels

We claim
$$
 (f_{k,x})_b=(f_k)_b+2(f_{k,t})_b+e_k,\qquad
 |e_k|\le C\delta\sum_{j=1}^{k+1}|(\partial_t^j\eta)_b|,\quad k=1,2. \tag{E4}
$$
Use the exact boundary functions $\dot X=S(X,w_b)$ and $(\eta_x)_b=B(X,w_b)$. Suppress traces in this calculation. One differentiation gives
$$
 w_x+\dot X\eta_{xx}=B_x\dot X+B_w(w_t+\dot X w_x).
$$
Substitute (E2). The coefficient on $w_x$ tends to 1. Solving gives $w_x=J(X,w,w_t)$ smooth, zero at $(X,0,0)$ and affine in $w_t$, with derivatives $J_w=1,J_{w_t}=2$ at $(1,0,0)$ because $B_x=-2,\ S_w=-1/2$. Differentiate this solved relation along the boundary:
$$
 w_{tx}+\dot X w_{xx}=J_X\dot X+J_w(w_t+\dot X w_x)+J_{w_t}(w_{tt}+\dot X w_{tx}).
$$
Replace $w_{xx}$ by (E2) differentiated in time, including $-w_x\eta_{xx}$ in the numerator. Again solve with coefficient near one. The result is smooth in $X,w,w_t$, affine in $w_{tt}$ and at first order is $w_t+2w_{tt}$. This proves (E4) without a supremum bound on the highest time trace.

## Multiplier identities

For each of $f=p,f_1,f_2$ write its equation as
$$
 h z_t+2hU z_x+h(1+U')z-(h{\cal P})_x+h'({\cal P}-D f_x)=h S_f .
$$
The flux, stored spatial energy and source are
$$
\begin{array}{c|ccc}
 f&{\cal P}&{\cal V}& S_f\\ \hline
 p&(D+Z_x)p_x+p_x^2/2&(D+Z_x)p_x^2/2+p_x^3/6&F\\
 w&C_*w_x&C_*w_x^2/2&0\\
 w_t&C_*w_{tx}&C_*w_{tx}^2/2&2w_xw_{xx}.
\end{array}
$$
Indeed $h'=-hU/D$. Write $a_f=Z_{xt}$ for $p$ and $a_f=w_x$ otherwise. Define
$$
 E(f)=\int h(z^2/2+{\cal V})+\tfrac12 f_b^2,\qquad
 K(f)=\int h(f z+(1+U') f^2/2).
$$
Then $E(f)\asymp A(f)$. Multiplication by $z$ gives
$$
 E'(f)+\int h(R/D)z^2
 =\int [h S_f z-h'({\cal P}-D f_x)z+h a_f f_x^2/2]+{\cal B}_f,
$$
$$
 {\cal B}_f=h_b U_b z_b^2-h_b{\cal P}_b z_b+f_b(z_b+\dot X (f_x)_b)
             -\dot X h_b(z_b^2/2+{\cal V}_b).
 \tag{E5}
$$
The strictly positive bulk coefficient comes from $h(1+U')-(hU)'$. The leading boundary term is $z_b^2-(f_b+2z_b)z_b+f_b z_b=-z_b^2$.

Multiplication by $f$ instead gives
$$
\begin{aligned}
 K'(f)+\int h{\cal P}f_x+h_b{\cal P}_bf_b
 &=\int h z^2 +2\int [(hU)' f+hU f_x]z+2(hU)_b f_b z_b\\
 &\quad+\int [hS_f-h'({\cal P}-D f_x)]f\\
 &\quad-\dot X h_b(f_b z_b+(1+U'_b) f_b^2/2).
\end{aligned}\tag{E6}
$$
For decaying coefficients use $|f(x)|\le|f_b|+\sqrt{x-X}\|f_x\|_2$. In particular $\|h'f\|_2+\|(hU)' f\|_2\le C(|f_b|+\|f_x\|_2)$. Although $1+U'$ can be negative near the edge, the same pointwise bound gives $\int |U'| f^2\le C(|f_b|^2+\|f_x\|_2^2)$. Thus for fixed sufficiently small $\ell>0$,
$$
 {\cal E}(f)=E(f)+\ell K(f)\asymp A(f)+\|f\|_2^2 .
$$

## High levels

Using (E3),(E4) in (E5) and summing at $k=1,2$ gives
$$
 \sum E'(f_k)+c\sum(\|(f_k)_t\|_2^2+|(f_{k,t})_b|^2)\le C\delta D_H.
$$
In fact the nonzero high source is bounded in $L^2$ by $C\delta\sqrt{D_H}$, with $\|w_t\|_2$ already included there. All boundary errors in (E5) have a small coefficient by (E4), small $\dot X$ and $h_b,D_b=1+O(|\xi|)$. In (E6) the spatial product controls $c f_x^2$, and the boundary product controls $c|f_b|^2-C|z_b|^2$ up to $C\delta D_H$. Terms containing $z$ on the first line of (E6) cost an arbitrarily small multiple of $\|f_x\|_2^2+|f_b|^2$ plus a fixed multiple of $\|z\|_2^2+|z_b|^2$ by Young's inequality. The source pairs only with $w_t$ at level two. Thus first choosing $\ell$ small, then $\delta$ small,
$$
 {\cal E}_H'+cD_H\le0,\qquad {\cal E}_H=\sum_{k=1,2}{\cal E}(f_k). \tag{E7}
$$

## Base level

Here (E5) yields
$$
 E'(p)+cJ_0\le
 C(\delta^2/\tau+\varepsilon\tau^{-3/2}) A(p)
 +C|\dot X|\,|p_b|^2+C(\|F\|_2^2+\varepsilon^2\tau^{-3}). \tag{E8}
$$
In the bulk pair the flux error $O(\delta\tau^{-1/2}|p_x|)$ with $z$ by Young, and use (P1) on $a_p$. At the boundary,
$h_b{\cal P}_b=p_b+2z_b+O(\delta\tau^{-1/2}(|p_b|+|z_b|)+\varepsilon\tau^{-3/2})$ by (P3), and $h_b U_b=1+O(\delta)$. The two moving terms in (E5) cost $C|\dot X|(p_b^2+z_b^2+\varepsilon^2\tau^{-3})$, leaving the displayed term. In particular the coefficient $\|w_x\|_\infty$ does not multiply the base spatial energy, thanks to the cubic stored energy.

Using (E6) as above, with the extra source bounded by $C\|p\|_2\|F\|_2$, gives
$$
 {\cal E}'(p)+cD(p)\le C\big(\|p\|_2\|F\|_2+\|F\|_2^2+\varepsilon^2\tau^{-3}\big). \tag{E9}
$$
The unweighted moving term here is absorbed by smallness. The initial energies together are $O(\varepsilon^2)$ by the compact initial perturbations and the Gaussian tail of the profile difference. Since $\int_0^\infty\|F\|_2dt\le C\varepsilon$, integrating (E9) and absorbing $C\varepsilon\sup\|p\|_2$ gives
$$
 \sup{\cal E}(p)+\int D(p)\,dt\le C\varepsilon^2 .
$$
All bounds up to any bootstrap time use the same constants.

## Time weight and trace limit

Since $\int\|w\|_2^2dt\le2\int(\|p_t\|_2^2+\|Z_t\|_2^2)dt\le C\varepsilon^2$, (E7) gives $\int{\cal E}_H dt\le C\varepsilon^2$. Multiplying (E7) by $\tau$ now gives
$$
 \sup \tau{\cal E}_H+\int\tau D_H\,dt\le C\varepsilon^2 .
$$
In particular $\int\tau|\dot X|^2dt\le C\varepsilon^2$ by $|\dot X|\le C|w_b|$. Multiply (E8) by $\tau$. Its moving term is integrable by
$$
 \int\tau|\dot X|\,|p_b|^2dt
 \le\sup\sqrt\tau |p_b|\left(\int\tau|\dot X|^2dt\right)^{1/2}
      \left(\int |p_b|^2dt\right)^{1/2}
 \le C\delta\varepsilon^2.
$$
All other terms on the weighted right, including $E(p)$ from differentiating the weight, have integral bounded by $C\varepsilon^2$ by (P1),(E9). Hence $\sup\tau E(p)+\int\tau J_0\,dt\le C\varepsilon^2$. This improves (E1) for small enough data, including the supremum on $w_x$ by (E3).

Finally on a global solution the positive part of $(\tau E(p))'$ is integrable by the same inequality. Thus the nonnegative function $\tau E(p)$ has a finite limit, necessarily zero since $\int E(p)dt<\infty$. In particular $p_b=o(\tau^{-1/2})$. This step uses integrability as well as boundedness of the weighted energy.
