# A dissipative viscosity with no uniform small-BV estimate

Denis Titov · Independent researcher · AI-assisted research draft · PC-1656

## 1. What fails

Consider $u_t+f(u)_x=\epsilon(B(u)u_x)_x$ on the line. Even **uniformly positive definite symmetric physical viscosity**, strict hyperbolicity, a strictly convex entropy with positive **semidefinite** viscous entropy dissipation and strict spectral decay at each nonzero frequency do not imply a viscosity-independent total variation bound. For one fixed, compactly supported, arbitrarily small BV datum we obtain
$$
  {\rm TV}(u^\epsilon(1))\asymp \delta\,\epsilon^{-1/8}.
$$
Here $\delta>0$ is the jump size in the first field. Section 5 gives a version with genuinely varying diffusion and non-affine flux. In the linear example we also prove a sharp error order in $L^1$ despite the divergence of the variation. A [separate theorem](criterion.md) characterizes uniform variation bounds in the constant-coefficient entropy-dissipative class with positive definite physical diffusion, in any dimension.

These are negative and restricted positive results for [PC-1656](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1656). Strict entropy coercivity, general nonlinear systems and the full question of admissibility with singular viscosity are distinct issues.

## 2. The two fields

Take
$$
 A=\begin{pmatrix}0&1\\0&1\end{pmatrix},\quad
 B=\begin{pmatrix}1&1\\1&2\end{pmatrix},\quad
 H=\begin{pmatrix}1&-1\\-1&2\end{pmatrix},\quad f(u)=Au.
$$
The speeds are $0,1$. The two leading principal minors of both $B,H$ are $1,1$. Also $HA=\operatorname{diag}(0,1)$ and $HB=\left(\begin{smallmatrix}0&-1\\1&3\end{smallmatrix}\right)$. Thus $\eta=u^THu/2$, $q=u_2^2/2$ satisfy
$$
 \eta_t+q_x=\epsilon(u^THBu_x)_x-3\epsilon |(u_2)_x|^2 .
$$
In the coordinates $u=Rv$, $R=\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)$, transport is $D=\operatorname{diag}(0,1)$, diffusion is $C=R^{-1}BR=\left(\begin{smallmatrix}0&-1\\1&3\end{smallmatrix}\right)$, and entropy is Euclidean. Set $T=t/\epsilon$, $X=x/\epsilon$. Use $\widehat v(k)=\int e^{-ikX} v(X)\,dX$ and denote the matrix kernel at unit viscosity by $G_T$. Its symbol is $\exp[T M(k)]$ where
$$
 M(k)=-ikD-k^2 C,\qquad
 \lambda^2+(ik+3k^2)\lambda+k^4=0 .
$$
An eigenvector with zero real decay at real $k\ne0$ would have second entry zero by the entropy identity, contradicting the lower-left entry $-k^2$. At the origin $M(k)/k$ has simple eigenvalues after analytic extension. The two analytic branches and spectral projections satisfy
$$
 \lambda_0=ik^3-3k^4+O(k^5),\qquad
 \lambda_1=-ik-3k^2-\lambda_0,\qquad
 P_j(k)=E_{j+1,j+1}+O(k).
$$
Indeed, substituting $ik^3-3k^4$ in the quadratic leaves order six and the roots are separated at order one in $k$. All expansion bounds here can be differentiated on a sufficiently small fixed neighborhood.

## 3. A fixed jump and the sharp growth rate

We use the Fourier inequality
$$
 \|\check m\|_1\le C\|m\|_2^{1/2}\|\partial_k m\|_2^{1/2} . \tag{1}
$$
Apply Cauchy–Schwarz with $1+(X/L)^2$, use Plancherel and optimize $L$. A linear phase can be removed first by translation. Constants below are independent of $T\ge1$.

Cut off smoothly near zero. For the slow multiplier the two norms on the right are $O(T^{-1/8})$ and $O(T^{3/8})$ by $e^{-cTk^4}$ and the derivative factor $O(1+Tk^2)$. For the fast multiplier remove $e^{-ikT}$ and use $e^{-cTk^2}$ with derivative factor $O(1+T|k|)$. Its norms are $O(T^{-1/4})$ and $O(T^{1/4})$. Away from zero a compact frequency interval has a uniform spectral gap and yields exponential decay in both norms by a finite cover of resolvent contours in the left half-plane. At large frequencies use the physical coordinates, where the symmetric part of $-ikA-k^2 B$ is at most $-c k^2 I$ as a Hermitian form. Differentiation of the exponential costs at most $CT(1+|k|)$ by Duhamel. Thus
$$
 \|G_T\|_1\le C(1+T^{1/8}).
$$
This also holds for $0<T<1$ by scaling $\kappa=k\sqrt T$ and applying (1) to the Gaussian bound $C e^{-c\kappa^2}$ and its derivative estimate $C(1+|\kappa|)e^{-c\kappa^2}$.

Set $t=1$, so $T=1/\epsilon$. Take $u(0,x)=\delta e_1{\bf1}_{[0,1]}(x)$, identical for all $\epsilon$. In $X$ the derivative of its evolution in characteristic coordinates is
$$
 \delta\,[G_T(X)-G_T(X-T)]e_1 .
$$
Variation is invariant under the spatial rescaling. For the lower bound apply the row multiplier $\chi(T^{1/4}k)e_1^T P_0(k)$ where $0\ne\chi\in C_c^\infty(1,2)$. It costs a bounded $L^1$ factor by (1) in $y=T^{1/4}k$. Suppress $\delta$. After dilation the relevant scalar inverse transform has symbol
$$
 a_T(y)e^{i\phi_T(y)} (1-e^{-iT^{3/4}y}),\quad
 a_T=\chi(y)e_1^TP_0(T^{-1/4}y)e_1\,e^{T\Re\lambda_0(T^{-1/4}y)},
 \quad \phi_T=T\Im\lambda_0(T^{-1/4}y).
$$
The amplitudes converge in $C^1$ to $\chi e^{-3y^4}$. The squared $L^2$ norm of the inverse transform tends to $2\|\chi e^{-3y^4}\|_2^2/(2\pi)>0$ by oscillatory cancellation of the cross term. The second derivative of the phase is $6T^{1/4}y+O(T^{-1/4})$, unchanged by either translation or the inverse Fourier phase. The second derivative van der Corput bound gives $L^\infty=O(T^{-1/8})$. The inequality $\|h\|_1\ge\|h\|_2^2/\|h\|_\infty$ proves the claimed lower bound. The kernel estimate proves the upper bound. The datum has TV $2\delta$ and is admissible at arbitrarily small amplitude.

## 4. Convergence and sharp error for the slow jump

Write $S^\epsilon_t$ for the solution operator and $S^0_t$ for independent translation of the characteristic components at speeds $0,1$. For scalar BV data in the first direction,
$$
 \|(S^\epsilon_t-S^0_t)(e_1 h)\|_1
 \le C\epsilon T^{3/8}\,{\rm TV}(h),\qquad T=t/\epsilon\ge 1. \tag{2}
$$
For the second characteristic direction $Re_2$ replace $T^{3/8}$ by $T^{1/2}$. Consequently there is $L^1$ convergence for each fixed time for BV data even though the $L^1$ operator norms need not stay bounded. The estimates apply to differences even when individual far-field states are nonzero.

Indeed, divide the difference of the two Fourier multipliers applied to the initial direction by $ik$ and convolve with the derivative measure. Conversion of spatial norms supplies the factor $\epsilon$. On the high-frequency cutoff the translated constant term divided by $k$ has bounded inverse $L^1$ norm by (1), and the parabolic term is exponentially small. On the low cutoff, for input $e_1$ in characteristic coordinates, use $P_0 e_1=e_1-P_1 e_1$. The correction $(P_1 e_1)/(ik)$ is smooth, multiplied by $e^{T\lambda_1}-e^{T\lambda_0}$, costing $O(1+T^{1/8})$ by Section 3. It remains to bound
$$
 \chi_0(k)(e^{T\lambda_0(k)}-1)/(ik).
$$
On $|k|\le 2T^{-1/3}$ with a smooth cutoff, rescaling $k=T^{-1/3}y$ gives a bounded $C^1$ compactly supported family times $T^{1/3}$, including at zero. On dyadic shells $|k|\asymp b\gtrsim T^{-1/3}$, (1) in $k/b$ bounds the cost by
$$
 Cb^{-1}\{1+(1+Tb^3)^{1/2}e^{-cTb^4}\}.
$$
The first term sums to $O(T^{1/3})$. The growing part is bounded by $C\sqrt{T}\sum_b b^{1/2}e^{-cTb^4}=O(T^{3/8})$, proving (2). For the second field remove the translation, use $T^{-1/2}$ in the central region and $b^{-1}(1+(1+Tb^2)^{1/2}e^{-cTb^2})$ outside. Terms from the other projection are again $O(1+T^{1/8})$.

For $h=\delta{\bf1}_{[0,1]}$ and $t=1$, the lower bound in Section 3 applies with amplitude divided by $iy$ and a factor $T^{1/4}$ outside. The filtered inviscid term has norm only $O(T^{1/4})$ because its two terms are translates of a uniformly smooth band. After conversion to physical units the error is bounded above and below by positive constants times $\delta\epsilon^{5/8}$. Thus the state converges to the stationary first jump. Its growing variation is real and cannot be inferred from a small error in the state alone.

## 5. A nonconstant symmetric diffusion along the solution

Here is a triangular three-field system exhibiting the same failure. Fix a large constant $D_*>4$, independent of $\epsilon$. In physical coordinates set
$$
 f(u,w)=(Au,3w+w^2/2),\qquad
 B_{\rm full}(u,w)=\operatorname{diag}(b(w)B,1),\qquad
 b(w)=1+\tfrac14\tanh w.
$$
For $|w|\le1/2$ the speeds $0,1,3+w$ are distinct. The entropy is $\eta(u)+w^2/2$, with flux $q(u)+3w^2/2+w^3/3$. Entropy production has dissipative quadratic form $3b(w)|(u_2)_x|^2+|w_x|^2$. All physical diffusion matrices are symmetric uniformly positive, with uniform spectral decay away from zero on any compact nonzero frequency interval when coefficients are frozen. The scalar component is genuinely nonlinear. Its state modulates the noncommuting diffusion in the other two equations.

Use the preceding jump data supported on $[0,1]$, and a smooth nonzero bump $w(0,x)$ supported in $[D_*,D_*+1]$, of arbitrarily small amplitude and variation. Both profiles are fixed. The scalar equation has the maximum principle, so $|w|\le 1/2$ for all time. The linear uniformly parabolic equation for $u$ then has a global solution for each $\epsilon>0$. The coefficient $b(w)$ varies, including for positive times. We quantify the effect of separating the data. No exact finite propagation of a heat equation is assumed.

Write $\bar u$ for the solution at $b=1$ and $z=u-\bar u$. Below, $0<\epsilon\le1$, $0\le t\le1$. Constants $C,C_0,C_1,\ldots$ in exponential growth terms can be chosen independently of $D_*$. For any fixed $a>0$ the entropy of the scalar equation with exponential weight gives
$$
 \|e^{-ax/\epsilon}w(t)\|_2^2
 \le C e^{(C_a-2aD_*)/\epsilon}.
$$
For the use below the pointwise version follows directly from comparison. In the linear equation with drift $3+w$ both $w$ and $-w$ are bounded above by $\|w(0)\|_\infty\exp[(a(x-D_*)+(a^2+4a)t)/\epsilon]$. In particular $|b(w)-1|\le C e^{(C_a-aD_*/2)/\epsilon}$ on $x\le D_*/2$. These weighted estimates can equivalently be obtained by truncated weights and passage to the limit.

For the other half-line use the physical positive definiteness of $B$. Multiplying the constant equation by $e^{2ax/\epsilon}\bar u$ and applying Young's inequality gives
$$
 \frac{d}{dt}\|e^{ax/\epsilon}\bar u\|_2^2+
 c\epsilon\|e^{ax/\epsilon}\bar u_x\|_2^2
 \le (C_a/\epsilon)\|e^{ax/\epsilon}\bar u\|_2^2.
$$
The initial squared norm is $\le\delta^2 e^{2a/\epsilon}$. Also use the same estimate at $a=0$. It follows, fixing $a=1$ and splitting at $D_*/2$, that
$$
 \epsilon\int_0^1\|(b(w)-1)B\bar u_x\|_2^2\,dt
 \le C\delta^2 e^{(C_0-D_*)/\epsilon}.
$$
The equation for $z$ has principal coefficient $b(w)B$ and forcing $\epsilon\partial_x[(b(w)-1)B\bar u_x]$. Unweighted physical energy and Young's inequality cost at most a further $C e^{C_1/\epsilon}$, giving $\|z(1)\|_2\le C\delta e^{-c/\epsilon}$ once $D_*$ is sufficiently large. These energy arguments use only $L^2$ initial values and are justified by smooth approximation.

The lower bound for the filtered derivative is stable under this error. In $X$, $\|z(1,\epsilon\,\cdot)\|_2\le C\delta\epsilon^{-1/2}e^{-c/\epsilon}$. Differentiation and the cutoff in Section 3 cost at most $CT^{-1/4}$ in $L^2$ and $CT^{-3/8}$ from $L^2$ to $L^\infty$ by the bandwidth. For the constant solution the same filtered derivative in $X$ has $L^2$ norm $\gtrsim\delta T^{-1/8}$ and $L^\infty$ norm $\lesssim\delta T^{-3/8}$. Thus the varying system still has variation at least $c\delta\epsilon^{-1/8}$. This establishes failure in the state-dependent class. It only asserts a lower bound there. The amplification is generated by the two-field linear mechanism, not by a coupling of two nonlinear shocks.

