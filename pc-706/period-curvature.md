# Uniform convexity of the period in Wright’s equation

Denis Titov (DTitovAI), 3 December 2026. Computer-assisted partial result for PC-706.

Put $p=\pi/2$. For $\alpha>p$ let $L(\alpha)$ be the least period, measured in units of the delay, of the slowly oscillating periodic solution of

$$y'(t)=-\alpha y(t-1)(1+y(t)),\qquad y>-1.$$

**Theorem.** On $p<\alpha\le7/2$ this period is twice continuously differentiable and satisfies $L'(\alpha)>0$ and $L''(\alpha)>4/5$. It extends from the right to $L(p)=4$, with $L'(p+)=4/[p(3p-1)]$. Consequently

$$L(\alpha)>4+\frac{4(\alpha-p)}{p(3p-1)}+\frac{2}{5}(\alpha-p)^2\qquad(p<\alpha\le7/2).$$

Van den Berg and Jaquette established near-Hopf monotonicity up to $p+0.006830$. Jaquette's Conjecture 7.1 asks for global monotonicity and distinguishes evidence up to 6 and a large-parameter estimate for the *value* of $L$ from a derivative estimate. Searches for subsequent proofs of monotonicity, convexity and period derivatives located no earlier uniform second-derivative bound on the interval above. Our earlier submission established strict growth through 2.002. [Van den Berg and Jaquette](https://arxiv.org/abs/1704.00029) · [Jaquette, Theorems 1.1–1.2 and Conjecture 7.1](https://arxiv.org/abs/1801.09806) · [Balázs and Röst, §4.1](https://www.math.u-szeged.hu/~balazsi/articles/BalazsRost2020.pdf) · [Earlier submitted certificate](https://github.com/DTitovAI/physics-commons-research/tree/1d84e56e9855bd0f0316750bf0c680f184c37f6f/pc-706)

## Fourier equations and orbit identification

Write $y(t)=\sum c_k e^{ik\omega t}$, with $c_{-k}=\overline{c_k}$, $c_0=0$, and phase fixed by $c_1>0$ real. Let $\tau=\omega/\alpha$, $(E_\omega c)_k=e^{-ik\omega}c_k$, and $(Hf)_k=f_k/(ik)$ for $k\ne0$, with $(Hf)_0=0$. At fixed $\omega$ solve

$$F(\tau,c;\omega)=\tau c+H[E_\omega c+(E_\omega c)*c]=0.$$

The omitted constant mode gives $y'=-\alpha y(t-1)(1+y)+K$. If $K\ne0$, all zeros of $1+y$ would be simple crossings with derivative $K$, impossible for a periodic scalar function. If $K=0$, the homogeneous linear equation for $1+y$ excludes any zero unless $1+y$ vanishes identically. Its mean is 1, so $1+y>0$. Integrating $y'/(1+y)$ over a period now forces $K=0$. The first Fourier harmonic is nonzero, so the least period is $2\pi/\omega$. This period exceeds 1 in every chart. In the logarithmic variable $\log(1+y)$ the lap-number inequality in the proof of Jaquette's Theorem 1.2 gives least period $<2/(N-1)\le1$ for any rapidly oscillating orbit (odd lap number $N\ge3$). Our orbit is therefore slowly oscillating. Theorem 1.1 identifies it up to time translation for each $\alpha$. This also identifies the period on overlapping charts. [Jaquette, pp. 36–37](https://arxiv.org/pdf/1801.09806#page=37)

## Validated continuation at nonzero amplitude

Take $\omega=w+dt$ with $-1\le t\le1$. Define $|z|_* =|\Re z|+|\Im z|$ and $|c|_j=\sum_{k\ne0}|k|^j|c_k|_*$ for $j=0,1,2$. For convolutions retain the zero coefficient before projection and include it with weight 1 in order zero. Use domain norm $8|\delta\tau|+|h|_1$ and range norm $|f|_1$. A complex phase at a fixed parameter has operator norm at most $S=3/2$. The convolution bounds follow from $|ab|_*\le |a|_*|b|_*$ and $|k+l|\le |k|+|l|$.

The certificate constructs a polynomial $P=(T,C)$ of degree 7 in $t$ with Fourier cutoff $n$. A floating-point solve supplies the starting value. The construction refines its centre with Arb, then recursively solves the low-mode Taylor equations and takes dyadic midpoints. All ensuing bounds are evaluated from the resulting polynomial. Define $A$ by the inverse of the real low-mode Jacobian at $(P(0),w)$ and by the scalar $1/T(0)$ on the tail. Arb encloses the finite inverse, and its weighted column sums together with $1/T(0)$ bound the operator norm by $M$.

Write $J=D_xF$, $x=(\tau,c)$. To bound $\|I-AJ(P,\omega)\|$ along the cell, add the centre defect and the supremum of the derivative of $AJ(P,\omega)$ in each real input column; take the largest column sum. At the centre, low columns have zero low-mode defect. For input frequency $j\le2n$ the code includes every nonzero output, up to $3n$. At $j>2n$ only the tail is reached. After the diagonal cancels, the centre column is bounded by
$$\frac{S(1+2|C(0)|_0)}{T(0)(2n+1)}.$$
The derivative along $t$ in such a column is bounded by
$$\frac{1}{T(0)}\left(|T'|+Sd(1+C_0)+\frac{S(2V_0+dC_1)}{2n+1}\right),$$
where $C_j=\sup|C|_j$ and $V_j=\sup|C'|_j$ may be replaced throughout by polynomial upper bounds. These estimates use $|h|_0/|h|_1=1/j$ on one column. The phase derivative on the input cancels that factor once. The resulting bound, including all enumerated columns, is $Q_0$.

Set $G(t)=F(P(t),w+dt)$. Obtain $Y_j\ge\sup\|A G^{(j)}\|$, $0\le j\le2$, and $R_2\ge\sup|G|_2$ by convolving signed Fourier polynomials, applying $A$ before taking norms, and summing absolute values of their parameter coefficients. Expand the phase to order $K=12$. In derivative $j$, its Taylor remainder on the real cell has norm at most $S(|k|d)^{K+1}/(K+1-j)!$ by the integral Taylor formula. Leibniz' rule includes its products with $C$ and its derivatives. The residual vanishes above Fourier frequency $2n$.

For a domain ball of radius $E$ about $P$, the change of $J$ at fixed frequency is at most $\Delta=(1/8+2S)E$ by the scalar–Fourier product and the two convolutions. Take $E$ to be the upward-rounded $2Y_0/(1-Q_0)$. The program checks $Q=Q_0+M\Delta<1$ and $Y_0+QE<E$. The contraction $x\mapsto x-AF(x,\omega)$ gives a root for every $t$ and $\|(AJ)^{-1}\|\le1/(1-Q)$ there. The finite inverse and the scalar tail make $A$ an isomorphism. The certificate also checks $\tau>0$ and $c_1>0$.

### Two parameter derivatives

A second spatial norm is needed for differentiating the delayed Fourier phase twice. Subtract the root equation from the predictor equation and apply $H$ and the weighted product inequality. For the coefficient error this gives
$$|c-C|_2\le E_{(2)}=\frac{R_2+(E/8)C_2+SE(1+2C_0+2E+2C_1)}{\min\tau}.$$

The implicit function theorem gives a $C^1$ solution into the first Fourier space. In the frequency derivative, strong continuity on any fixed vector follows by dominated convergence. In the Jacobian mode columns, $H$ gives operator-norm continuity of the shifted input, including its convolution with $c$. For example use the order-zero convolution estimate after $H$, with the input bounded in the first norm. The root equation $\tau c=-H[E_\omega c+(E_\omega c)*c]$ then lifts continuity into the successive spatial norms. The differentiated equation for the tangent similarly lifts its continuity one spatial order at a time. To differentiate the tangent equation, take its difference quotient, put the Jacobian at the new parameter on the left, and take its inverse there. The difference quotient on the right acts on fixed spatially regular vectors and converges in the first space by these shift estimates. This justifies a continuous second parameter derivative in that space.

Let $P_j=\sup\|P^{(j)}\|$ for $j=1,2$. Subtract the first and second total derivatives of $F(x,t)=0$ and $F(P,t)=G$. Multiplication by $A$ and the inverse bound give the following bounds on $\|x'-P'\|$ and $\|x''-P''\|$ in normalized $t$.
$$e_1=\frac{Y_1+M[\Delta P_1+SdE(1+C_0+E+C_1)]}{1-Q}.$$
$$\begin{aligned}
(1-Q)e_2={}&Y_2+M\big[\Delta P_2+(2/8+2S)e_1(2P_1+e_1)\\
 &+2Sd\{(1+C_0+C_1+2E)e_1+E(V_0+V_1)\}\\
 &+Sd^2\{(1+C_0+E)E_{(2)}+C_2E\}\big].
\end{aligned}$$
The three terms following $\Delta P_2$ come from $F_{xx}$, $2F_{xt}$ and $F_{tt}$. The second $x$ derivative is a constant bilinear map at each frequency. A derivative on the phase costs $d|k|$, which accounts for the second spatial error norm in the final term.

For $a(\omega)=\omega/\tau$, enclose $\tau_\omega$ and $\tau_{\omega\omega}$ by differentiating $T$ and adding errors $e_1/(8d)$ and $e_2/(8d^2)$. Verify $a'<0$ and use
$$L'=-\frac{2\pi}{\omega^2 a'},\qquad L''=\frac{2\pi(2a'+\omega a'')}{\omega^3(a')^3}.$$
The parameter endpoints are evaluated with the radius $E/8$ on $T(\pm1)$ and rounded *inwards* to multiples of $10^{-10}$. The union of all rounded parameter intervals is checked for gaps with integer comparisons. Derivative enclosures and contraction upper bounds are rounded *outwards*. [Executable regular-cell certificate](frequency.py) · [Band-by-band enclosures](curvature_certificate.json)

## The zero-amplitude endpoint

Take $\omega=p-dt$, $0\le t\le1$, $d=10^{-5}$. Decompose $c=rO+r^2 B$ where $O$ has odd harmonics, $O_{\pm1}=1$, $B$ has nonzero even harmonics, and $s=r^2$. Write $\mathcal B(a,b)=H[(E_\omega a)*b]$. Dividing the odd and even equations by $r$ and $r^2$ gives regular equations at $r=0$.
$$\begin{aligned}
F_o&=\tau O+HE_\omega O+s[\mathcal B(B,O)+\mathcal B(O,B)],\\
F_e&=\tau B+HE_\omega B+\mathcal B(O,O)+s\mathcal B(B,B).
\end{aligned}$$
At $t=0$, $\tau=1$, $s=0$, $O^0_{\pm1}=1$, $B^0_2=(2-i)/5$, $B^0_{-2}=\overline{B^0_2}$, with all other harmonics zero. Denote the inverse of this exact Jacobian by $A_0$. The fundamental complex row is $f_1=\delta\tau+(3+i)\delta s/5$, giving $\delta s=5\Im f_1$ and $\delta\tau=\Re f_1-3\Im f_1$. Subtract $\delta s[\mathcal B_0(B^0,O^0)+\mathcal B_0(O^0,B^0)]$ from the odd rows and divide harmonics $|k|\ge3$ by $1+(-i)^k/(ik)$. In the even rows subtract $\delta\tau B^0+\delta s\mathcal B_0(B^0,B^0)+\mathcal B_0(\delta O,O^0)+\mathcal B_0(O^0,\delta O)$ and divide by the same diagonal. Here subscript 0 evaluates at $\omega=p$.

Use a Banach space of twice continuously differentiable coefficient functions with norm
$$\|c\|_{\mathcal W}=\sum_{j=0}^2\sum_k\frac{(1+|k|)^{2-j}}{j!}\left(\|\Re c_k^{(j)}\|_\infty+\|\Im c_k^{(j)}\|_\infty\right).$$
A scalar occupies mode zero; add the four component norms in the domain. The convolution estimate in this norm follows from Leibniz' rule and $1+|k+l|\le(1+|k|)(1+|l|)$. The constant operator $A_0$ acts on each derivative separately. Direct real column sums for modes 1 through 4 with exponents 0, 1 and 2 give $M_0=\|A_0\|\le9.563$. Even input modes in the remaining tail are diagonal. For an odd input $|k|\ge5$ its inverse diagonal costs at most $5/4$. The two even neighbours have $|k\pm1|\ge4$, inverse diagonal norm at most $4/3$, coupling at most $2/|k\pm1|$, and weight ratio at most $(7/6)^2$. Their total column including the original odd mode costs at most $(5/4)[1+2(4/3)2(7/6)^2/4]<4$.

For a variable phase the two component suprema in $\mathcal W$ may occur at different $t$. Use $D=2(1+d+d^2/2)$ as phase-operator bound. If one argument in $\mathcal B$ is a constant base vector of bandwidth $m$, replacing $\mathcal B_0$ by $\mathcal B$ costs at most $\epsilon_m=2[(m+2)d+d^2/2]$ times the product of norms. The same bound with $m=0$ applies to $H(E_\omega-E_p)$. Indeed the undifferentiated phase difference on mode $k$ costs $2|k|d$. The integrated nonzero output at frequency $h$ divides by $|h|$, and $|k|/|h|\le 1+m$ when shifting the variable factor. When shifting the fixed factor $|k|\le m$. For derivatives landing on the phase, each $|k|$ uses one of the spatial weights lost per parameter derivative. This gives the remaining $2d+d^2$ after summing the Leibniz coefficients.

Use $A_0$ recursively to cancel each degree through six in the Taylor predictor. Bound the residual by expanding the phase through order ten, computing every coefficient of both polynomial residuals including all product harmonics. If $k_{\max}$ is the predictor bandwidth, the remainder multiplier in $\mathcal W$ costs at most $\rho=2(k_{\max}d)^{11}\sum_{j=0}^2 1/[j!(11-j)!]$. Add $\rho[U+V+U^2+B_s(2UV+V^2)]$ to the polynomial residual bound, where $U,V,B_s$ bound the predictor norms of $O,B,s$. Multiplying by $M_0$ gives $Y$.

Take radius $E=8Y$ rounded upwards. Let $d_o,d_e,d_\tau,b$ bound $\|O-O^0\|,\|B-B^0\|,\|\tau-1\|,\|s\|$ on the entire ball. Set $u_0=\|O^0\|$, $v_0=\|B^0\|$, $u=u_0+d_o$, $v=v_0+d_e$. By differentiating the two regular equations, the changes in the $\tau,s,O,B$ column blocks of the Jacobian from the exact base are bounded respectively by
$$\begin{aligned}
&d_o+d_e,\\
&D[2(d_eu+v_0d_o)+d_e(v+v_0)]+\epsilon_2(2u_0v_0+v_0^2),\\
&d_\tau+\epsilon_0+2bDv+2Dd_o+2\epsilon_1u_0,\\
&d_\tau+\epsilon_0+2bD(u+v).
\end{aligned}$$
The maximum times $M_0$ bounds the contraction by $Q<0.783$, with $Y+QE<E$ and $E<5.11\times10^{-27}$. Iteration starting from the predictor preserves the exact base value at zero. The certificate proves $s'(t)>0$ throughout. Thus for $t>0$ the actual waveform has first harmonic $\sqrt{s}>0$. The norm controls scalar value and first derivative errors by $E$, and second derivative errors by $2E$. The same period formulas as above give the Hopf enclosures. [Executable endpoint certificate](hopf.py)

For the exact endpoint derivatives put $\delta=p-\omega$. The order-one corrections in $\delta$ are $\tau_1=-3$, $s_1=5$, $O_{3,1}=(1-3i)/4$, $B_{2,1}=(63-9i)/50$, and $B_{4,1}=-(13+16i)/85$, with their conjugates. Substitution gives zero first-order residual. The remaining order-two fundamental residual is $(26+27i)/5$, before adding the second-order unknowns. Applying $-A_0$ gives $\tau_2=11$ and $s_2=-27$. The $C^2$ solution hence satisfies $\tau=1-3\delta+11\delta^2+o(\delta^2)$ and $\alpha=p+(3p-1)\delta-(2p+3)\delta^2+o(\delta^2)$. Substitution into $L=2\pi/(p-\delta)$ yields the stated slope and
$$L''(p+)=\frac{8(2p^2+6p-1)}{p^2(3p-1)^3}.$$
The quadratic lower bound follows by integrating $L''>4/5$ twice.

## Coverage and independent numerical control

The frequency computation used 1,638 closed cells in 21 bands at 112-bit precision, with Fourier cutoff from 14 to 176. Their connected union of certified parameter ranges contains $[1.5708308891,3.5089227896]$. The 160-bit Hopf computation extends from $p$ to at least $1.5708334500$, so the two proofs overlap. The Hopf chart certifies $L''\ge0.8460478307$ and the regular cells certify $L''\ge0.8466671006$ on their respective ranges. Rounding the uniform claim to $4/5$ leaves a margin. [Machine-readable bounds](curvature_certificate.json)

For a numerical check in physical time, start at $\log(1+y)=0.35$ on $[-1,0]$. Integrate the log equation and its first two variational equations for 300 delays. At each late upwards zero $T$ of $z=\log(1+y)$ use $T'=-z_\alpha/z_t$ and $T''=-(z_{\alpha\alpha}+2z_{t\alpha}T'+z_{tt}(T')^2)/z_t$. Subtract the sensitivities of adjacent crossings to recover the two period derivatives. Independently repeat the scalar integration at five nearby parameters and use fourth-order centred differences. At $\alpha=1.7,2,2.5,3,3.5$ the two time-domain curvature estimates agree within $3.2\times10^{-6}$. For each sample, a separate Fourier cell certifies inclusion of the requested $\alpha$ and encloses both numerical estimates of each derivative. At $\alpha=3.5$ the time-domain calculation gives $L=9.76598563$, $L'=6.65092280$ and $L''=5.68508851$. The theorem relies on the interval certificate. [Time-domain implementation](time_derivatives.py) · [Numerical control](derivative_crosscheck.json)

The official V1 target quantifies over every $\alpha>p$. Running its original checker on this finite-interval submission produces the recorded verdict about the absent global Lean proof. The manuscript and Arb code are supplied for independent reproduction and expert review of the partial result. [Official checker output](check_output.txt) · [PC-706](https://openrsi-foundation.github.io/openrsi-physics/#commons/p/PC-706) · [Official package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000706)
