# Keeping the signed second variation in a continuous shear-instability bound

## 1. Result and dependencies

For [Shuai Meng's revision 2 of PC-90029](https://github.com/OpenRSI-Foundation/physics-commons/issues/405), I obtain the following enclosure by a computer-assisted proof submitted for review.
$$
 0.07363524486874\ \le\ \Gamma_*\ \le\ 0.07448.
$$
Its width is $0.00084475513126$. The reduction from the frozen width is exactly $1/\sqrt{12}-0.07434022057126>0.21433$. Even retaining the frozen lower endpoint $0.07349546544$ gives width $0.00098453456<1/1000$. Thus the claimed result meets the complete-answer convention without requiring an exact optimizer.

[Maksim Krutikov](https://github.com/OpenRSI-Foundation/physics-commons/issues/714) previously proposed the upper endpoint $0.17$. [Zongzheng Zhang](https://github.com/OpenRSI-Foundation/physics-commons/issues/737) supplied the stronger lower witness used here and a proposed upper endpoint $0.076$. The improvement in that upper endpoint is $0.00152$. I build on [Zhang's proof](https://github.com/ZZongzheng0918/physics-commons-pc-90029/blob/c16c5064b58d8292465571b99ffcbdc8b682cccd/study/upper.md) and use his [interval implementation](https://github.com/ZZongzheng0918/physics-commons-pc-90029/blob/c16c5064b58d8292465571b99ffcbdc8b682cccd/study/moments.cpp) as a pinned dependency. Sections 2–4 below recall and check the ingredients needed from that work. Sections 5–6 give the additional certificate used in the difficult region. The key is to retain the actual complex square in the Riccati equation. Both halves of the channel share the same six real coefficients. Taking absolute values separately before exploiting that constraint can be expensive even at a single parameter point.

Use $U=\tanh z$, $N=\tfrac12\operatorname{sech}^2(4z)$ (reference **squared** frequency), $T=\tanh 48$, $s=\tanh(4z)/T$, $q=1+f$. On $[-1,1]$, $f$ is even, real, of degree at most 14 with $|f|\le1/2$. Both $\int_0^{12} N f(s)\,dz$ and $\int_0^{12} z^2 N f(s)\,dz$ vanish. For $k\in[3/20,4/5]$, $c=a+i b$, $b>0$, the continuous equation with zero boundary values at $z=\pm12$ is
$$
 w''=Vw,\qquad V=k^2+\frac{U''}{U-c}-\frac{N q}{(U-c)^2}.
$$
The objective is the supremum of $kb$ over all such nontrivial modes and admissible data, also allowing zero.

**Lower witness.** See [the input](https://github.com/ZZongzheng0918/physics-commons-pc-90029/blob/c16c5064b58d8292465571b99ffcbdc8b682cccd/submission/lower_input.json), [Meng's verifier and proof](https://gist.github.com/ShuaiMeng0601/15f56257c680cce80f85b9ed1770e44b/237d38dd8801503c04afe820c60d045fd0102f15) and [the replay](lower.json). At $k=0.6100042518973436$ the root square has center $0.33098932543456321+0.12071267477188221i$ and half-side $10^{-15}$. The six free even monomial coefficients are rational inputs. The two others are defined by solving the exact moment equations, with nonzero determinant enclosed by Arb. Bernstein tests in $s^2$ over 65,536 pieces certify the envelope. The outward Taylor integration with Picard remainder propagates the Dirichlet solution and its parameter derivative. The complex Krawczyk map contracts inside the square. This supplies an actual root and a lower growth endpoint above the stated decimal. The same program also passed Meng's frozen input here. The original lower construction and software are credited to their authors.

## 2. Why a single contour suffices

Write $g=w/(U-c)$. Integrating its equation against $\bar g$ yields
$$
 \int (U-c)^2 (|g'|^2+k^2|g|^2)=\int N q |g|^2 .
$$
With weight $|g'|^2+k^2|g|^2$, imaginary parts give mean $U=a$, and real parts give $a^2+b^2\le\operatorname{mean}(U^2)<1$. By reflection and conjugation it suffices to exclude
$$
 c=a+i\sigma/k,\qquad 0\le a\le1,\quad
 1/16\le k\le13/16,\qquad \sigma=7448/100000 .
$$
Indeed, fixing any admissible profile, the shot from the left wall with unit inward derivative is holomorphic in the upper half-plane and continuous in $k$ by Picard iteration on compact sets. Count its terminal zeros by the argument principle in $|\Re c|\le1,\ \sigma/k\le\Im c\le3$. The count is constant under variation of $k$ by the disk and bottom exclusions. It starts at zero at $k=1/16$. This covers every growing branch.

For inward time $t=12-z$ on the right, use $r=w_t/w$, so $\dot r=V-r^2$. On the left reflect space and conjugate, replacing $a$ by $-a$. Match at a physical plane $m\in\{0,9/64,1/4\}$ using right and reflected coordinates $m,-m$. A global mode requires
$$
 r_+(m)+\overline{r_-(-m)}=0 .
$$
All successful tubes ensure the two ratios stay finite to the cut. A bounded ratio cannot reach a first zero of the solution, by integrating the logarithmic derivative away from the initial wall.

On $8\le z\le12$, $|U-c|>0.091$, $|U''|\le8 e^{-2z}$, $N\le2e^{-8z}$. In particular
$$
 \int_8^{12}|V-k^2|\le4 e^{-16}/0.091+3 e^{-64}/(8\cdot0.091^2)<5\cdot10^{-6}.
$$
One may use $e^{-16}<1.126\cdot10^{-7}$ by the positive series for $e^{16}$ through degree 40. The difference from $k\coth(kt)$ tends to zero at the wall, and the linearized free flow has modulus at most one. A first exit at $9\cdot10^{-6}$ is ruled out by adding just $4(9\cdot10^{-6})^2$ to the last bound. The derivative of $k\coth(4k)$ lies in $[0,1]$ by $\sinh x\cosh x\ge x$ and $1-e^{-2x}\le2x$. Thus the initial radius at 8 uses the wavenumber half-width, the enclosure error of the nominal free value and the larger pad $10^{-5}$. This rechecks the wall estimate for the lowered contour.
## 3. A tube and its first variation

The following notation makes the error accounts in the implementation explicit. On a cell of length $h$ let $a_0,k_0$ have box radii $d_a,d_k$, $c_0=a_0+i\sigma/k_0$ in local coordinates and $D_0=U-c_0$. Take a lower bound $d$ on $|D_0|$ there using monotonicity of $U$. Set
$$
 \eta_c=\sqrt{d_a^2+(\sigma d_k/(k_0(k_0-d_k)))^2},\quad
 T_0=1/d,\quad J=1/(d-\eta_c),
$$
requiring $d>\eta_c$. Let $S,C_*,N_*$ majorize $1-U^2,|U''|,N$ throughout the cell. Put $W=-D_0^{-2}$ and $V_0=k_0^2+U''/D_0+NW$. Subtracting reciprocals bounds $|V-V_0-WN f|$ by
$$
 P_e=d_k(2k_0+d_k)+\eta_c T_0 J[C_*+(3/2)N_*(T_0+J)].
$$
Thus profile–parameter products are included.

For a cubic representative $p(x)=\sum_{j=0}^3p_jx^j$, $x\in[0,1]$ increasing inward, write $v_j$ for the Taylor coefficients of $V_0$ at the start in **physical distance**. The first three targets for $p_j$ are
$$
 a_1=h(v_0-p_0^2),\quad
 a_2=h(hv_1-2p_0p_1)/2,\quad
 a_3=h(h^2v_2-2p_0p_2-p_1^2)/3 .
$$
The representative need not solve these recurrences exactly. Let $T_j=T_0 S\sum_{i<j}T_i$ for $j=1,2,3$. These bound the normalized derivatives of $1/D_0$ by the reciprocal rule. For orders one through three the bounds for $U,U'',N$ are respectively $(S,S,S)$, $(4S,8S,3S)$, $(8N_*,32N_*,128N_*)$, by differentiating the hyperbolic functions and dividing by the factorial. It follows that a bound on $|V_0'''|/6$ is
$$
 V_3=3ST_0+8ST_1+4ST_2+C_*T_3+
 N_*\{128T_0^2+64T_0T_1+8(2T_0T_2+T_1^2)+2(T_0T_3+T_1T_2)\}.
$$
Set
$$
 \alpha=\sum_{j=1}^3 j|a_j-p_j|+h^4V_3+
 h\sum_{0\le i,j\le3,\ i+j\ge3}|p_i p_j|+hP_e .
$$
With dots for physical inward distance, the error $e=r-p$ satisfies
$$
 \dot e=-2pe+WN f+\rho-e^2,\qquad h|\rho|\le\alpha .
 \tag{1}
$$
Here the bound follows by the Taylor remainder and the ordered sum of all high terms of $p^2$. At each knot charge $\eta=|p(1)-p_{\rm next}(0)|$ for the possible jump in $e$, including the choice of final representative. The program stores upper bounds for $\alpha,\eta,|p|,|W|$ as **err, jump, P, W**.

Let $Y$ bound $|e|$ at the start, $G=2h\max(0,-\Re p_0+\sum_{i>0}|\Re p_i|)$, $H=(1-G)^{-1}$, $A=Y+\alpha+hN_*T_0^2/2$. Require $1-G-2hA>1/2$. While $|e|\le2A$, its upper norm derivative in $x$ is at most $(G+2hA)|e|+(A-Y)$ by (1). Taking the running supremum gives
$$
 |e|\le B=A/(1-G-2hA)<2A,
$$
so the condition persists. The homogeneous propagator on any forward substep has norm $\le e^G\le H$. Denote the full step factor by $g=\exp(-2h\sum p_j/(j+1))$. A safe end bound (**oldY**) is
$$
 Y_{\rm new}=|g|Y+H(\alpha+hN_*T_0^2/2+h B^2)+\eta .
$$

Let $\dot\ell=-2p\ell+WN f$ with zero initial value at coordinate 8 and no jumps. The bound $E$ on $|e-\ell|$ starts at the initial radius. Update by
$$
 E_{\rm new}=|g|E+H(\alpha+hB^2)+\eta .
$$
A separate account $R_{\rm def}$ starts at that same radius and uses the same update **without** $hB^2$. It covers only the propagated initial, defect and jump terms. All recurrences can use improved $Y$ at the next step by the argument below.

## 4. Six shared coordinates and all prefixes

Let $P_n$ be Legendre polynomials with $P_n(1)=1$, and $M_n=\int_0^{12} z^2N P_n(s)\,dz$. Since $N\,dz=T\,ds/8$, orthogonality and the two constraints give
$$
 f=\sum_{j=2}^7 b_j\phi_j,\qquad
 \phi_j=P_{2j}-r_jP_2,\qquad r_j=M_{2j}/M_2,\qquad
 \frac{(\sum r_j b_j)^2}{5}+\sum_{j=2}^7\frac{b_j^2}{4j+1}\le1/4 .
 \tag{2}
$$
In particular each $|b_j|<3$. The code indexes these coordinates from zero. At every sampled point $x$ the row $A(x)=(\phi_j(x))$ satisfies $|A(x)b|\le1/2$. The samples impose necessary conditions only.

For even $2\le n\le14$ the enclosure of $M_n$ is $H_n/(64n(n+1))\pm10^{-28}$ with $H_n$ the harmonic number. On the half-line with unnormalized argument $u=\tanh(4z)$ the integral is $\int_0^1\operatorname{atanh}^2(u)P_n(u)\,du/128$. Integrate the Legendre equation by parts to obtain $2\int_0^1\operatorname{atanh}(u)P_n'(u)\,du/[128n(n+1)]$. For odd $m$ the same equation gives $\int_0^1\operatorname{atanh}(u)P_m(u)\,du=1/[m(m+1)]$. The derivative expansion of $P_n$ uses $(2m+1)P_m$ for odd $m<n$, so the sum gives $H_n$. The endpoint terms vanish by the factor $1-u^2$ or parity. The physical tail is bounded by $\int_{12}^\infty2z^2 e^{-8z}dz<10^{-38}$, and the argument change at most $1-T<5\cdot10^{-42}$ costs at most $105(1-T)\int_0^{12}z^2N\,dz$ by the same derivative expansion. This leaves ample room in the pad.
On either path let $D(t)=\exp(-2\int_t^{t_{\rm cut}} p)$ and $K=DW$. Thus $\dot D=2pD$, $D_{\rm cut}=1$ and $D(t)\ell(t)=\int_{\rm start}^t K N f$. At knots $D$ is computed by multiplying the step factors backwards. On each cell with inward endpoint $i$, $|D|\le d_{\max}=H|D_i|$. With $P=\sum|p_j|$ and $P_1=\sum j|p_j|/h$, differentiation gives
$$
 \sup|K''|\le d_{\max} T_0^2
 (2P_1+4P^2+8PST_0+4ST_0+6S^2T_0^2)
$$
using $|\dot U|\le S,\ |\ddot U|\le2S$. Denote this bound times $h^2/8$ by $\chi$. The chord error in physical distance is at most $\chi$ by the Dirichlet Green function on the cell.

Replace that chord by the chord in $s$. The two fractional coordinates differ by at most $h/(1-8h)$: the change of $|s'|$ across a cell is bounded by $8h\max|s'|$ and the deviation of $s$ from its affine interpolant by $h^2\max|s''|/8$. Thus, summing along a prefix ending at $i$,
$$
 D_i\ell_i=Z_i b+\epsilon_i,\qquad
 |\epsilon_i|\le R_i=
 \sum_{\rm prefix}\frac{hN_*}{2}
 \left(\chi+\frac{h}{1-8h}|K_{\rm start}-K_{\rm end}|\right).
 \tag{3}
$$
$Z_i$ integrates the $s$-chord against each $N\phi_j$. On a cell with affine $s$ coordinate $u$ from 0 to 1 the outer and inner weights per power $u^r$ are $1/((r+1)(r+2))$ and $1/(r+2)$ multiplied by $T|\Delta s|/8$. On the negative side use evenness and swap weights. This is interval integration of polynomials by their full coefficients.

Here are the available prefix bounds. A norm bound on $D\ell$ advances by adding at most $hN_*[(|K_{\rm start}|+|K_{\rm end}|)/2+\chi]/2$ by the physical chord. To reduce it at selected knots, for any complex $z$ take $u_1=-z,\ u_j=Z_{ij}-r_j z$ for $2\le j\le7$. By (2) and real Cauchy–Schwarz in all directions,
$$
 |Z_i b| \le \sqrt{\big(\sum_{j=1}^7(4j+1)|u_j|^2+
 |\sum_{j=1}^7(4j+1)u_j^2|\big)/8}.
$$
Indeed use $b_1=-\sum r_j b_j$ and project the complex vector onto a real axis. Add $R_i$ for the true value. A further choice applies the linear support inequality (6) below to projections of $Z_i b$ in eight directions and then adds $R_i$. The listed directions differ from the exact unit vectors spaced by $\pi/8$ by less than $2\cdot10^{-6}$ in norm (e.g. by half-angle radicals). Thus their lengths are below $1.001$ and the maximum absolute projection is at least $0.98$ times the norm. The same argument applied directly to the physical chords accumulates bounds for eight projections of $D_i\ell_i$. From any valid bound $B_i^{\rm lin}$ on $|D_i\ell_i|$ use
$$
 Y_i=\min\{\text{oldY}_i,\ E_i+B_i^{\rm lin}/d_i\},\qquad 0<d_i\le|D_i|.
$$
If a refinement is unavailable keep the original valid estimate. This updates the **input** to subsequent cells without assuming anything about the terminal match.

## 5. Signed nonlinear contribution

The additional test in [second.hpp](second.hpp) uses (1) integrated exactly. At the cut, on a single path,
$$
 e_{\rm cut}=Z_{\rm end} b - \int D e^2\,dt+\xi,\qquad
 |\xi|\le R_{\rm def}+R_{\rm end}.
$$
All squares here are complex squares without conjugation. To compute a common real-coefficient quadratic form, approximate the integral by a trapezoid sum, then approximate its knot values by the square of the computed prefix divided by $D$. We give each error charge, including jumps.

* Within a cell $F=D e^2$ satisfies $\dot F=2D e(\rho+WN f-pe-e^2)$. Integration by parts gives a trapezoid error bounded by $h^2\sup|\dot F|/4$ since $\int_0^h|t-h/2|dt=h^2/4$. The resulting charge is
$$
 (h/2)d_{\max} B\, [\alpha+(h/2)N_*T_0^2+h B(P+B)] .
$$
* At the inward end of that cell replace the pre-jump value of $F$ by its post-jump value. Charge $(h/2)|D_i|\eta(B+Y_i)$ using the bounds on both sides. The initial endpoint is omitted with charge $(h_0/2)|D_{\rm start}|Y_{\rm start}^2$.
* Let $w_i$ be half the sum of the adjacent step lengths, using zero for a missing next step. Put $\Delta_i=E_i+R_i/d_i$. Then $|e_i-Z_i b/D_i|\le\Delta_i$. Replacing the term at this knot by $w_i(Z_i b)^2/D_i$ costs at most $w_i|D_i|\Delta_i(2Y_i+\Delta_i)$. In the far region (cell starting at local $z\ge2$) omit this proxy as well and charge $w_i|D_i|(Y_i+\Delta_i)^2$ additionally.

Consequently with $Q=\sum_{\rm retained}w_i Z_i^{\mathsf T}Z_i/D_i$ and $\mathcal E$ the sum of all those charges plus $R_{\rm def}+R_{\rm end}$,
$$
 |e_{\rm cut}-Z_{\rm end}b+b^{\mathsf T}Qb|\le\mathcal E .
 \tag{4}
$$
This is a nonasymptotic estimate. In particular there is no small-profile assumption and no uncharged third-order term.
## 6. Separation for the whole family

Combine the two paths by addition, conjugating the second. Write $v$ for the sum of the representatives, $Z,Q$ for the combined coefficients of (4), and $\mathcal E$ for the sum of its two error radii. Pick a real planar vector $d$ and denote projection by $d\cdot$. Put $L=d\cdot Z$, $R=d\cdot Q$. A lower bound for the projected match is
$$
 d\cdot v+L b-b^{\mathsf T} R b-|d|\mathcal E .
$$
For nonnegative numbers $\lambda_i,\tau$, consider the symmetric matrix
$$
 S=-R+\sum_i\lambda_i A_i^{\mathsf T} A_i+
       \tau\,\operatorname{diag}\big(1/(4j+1)\big)_{j=2}^7 .
$$
$A_i$ are sample rows from (2). The routine **positive** checks that all successive Schur pivots are strictly positive by interval elimination on the lower triangle. For any vector $b_0$, the nonnegativity of $(b-b_0)^{\mathsf T} S(b-b_0)$, the sample constraints and (2) now give the lower bound
$$
 d\cdot v-\tfrac14(\tau+\sum_i\lambda_i)-b_0^{\mathsf T}S b_0+
 (L+2 b_0^{\mathsf T}S)b-|d|\mathcal E .
 \tag{5}
$$
For the last linear form use, for any real row $l$ and any real weights $u_i$,
$$
 |l b|\le \tfrac12\sum_i |u_i|+
 3\sum_j |l_j-\sum_i u_i A_{ij}|.
 \tag{6}
$$
This follows by adding and subtracting the sampled forms and using $|b_j|<3$. All six residuals are charged. In particular simplex optimality, exact feasibility and coverage by a sampling grid are unnecessary. Artificial columns are discarded. The numerical center in **separate** is inspired by the previous lower witness in Legendre coordinates. It need not be admissible. Multipliers, directions and $\tau$ are heuristic proposals, used as actual binary numbers, with nonnegative quadratic multipliers and a fresh interval test of (5)–(6). A strictly positive lower endpoint excludes matching.

### Inherited tests on the other boxes

For clarity, these are the other sufficient tests used by [the dependency](https://github.com/ZZongzheng0918/physics-commons-pc-90029/blob/c16c5064b58d8292465571b99ffcbdc8b682cccd/study/upper.md) at the new threshold. The simplest accepts if $|v|>Y_++Y_-$. Otherwise use the combined first-order formula with error $E_++E_-$ from §3. Fold the kernels against even $f$ onto $[0,8]$. At positive physical $z$ above the cut sum the right and conjugated reflected coefficients. Below the cut both terms come from the reflected path. The coefficient at the cut agrees from either side because both terminal propagators are one. At zero take both limiting values. Reflect negative cells by reversing the endpoint order. Denote the resulting kernel by $K_F$ and the sum of the two physical chord errors by $\chi_F$.

* For a projected match subtract $a_*+b_*z^2$ from $d\cdot K_F$ inside the integral. The two moments cancel this on $[0,12]$ leaving at most $10^{-26}(|a_*|+144|b_*|)$ from the omitted tail since $\int_8^{12}N\le e^{-64}/4$. For each cell charge $hN_*/2$ times the average of the absolute endpoint residuals plus $|d|\chi_F+h^2|b_*|/4$ inside that same factor. The last term is the quadratic chord error. This covers both unrotated and rotated multiplier tests.
* Alternatively apply (3) to the folded kernel, with $\chi_F$ and its folded chord, then (6) to the six projected coefficients. The prefix refinements of §4 may reduce $E$ as described there. In both cases the test requires $d\cdot v$ to exceed all costs including $|d|(E_++E_-)$.

## 7. Coverage and arithmetic assumptions

The parameter cover starts with $[i/32,(i+1)/32]\times[j/16,(j+1)/16]$, $0\le i<32$, $1\le j\le12$. Centers and radii are dyadic. Each failed parent is subdivided into four closed boxes by bisection in both coordinates. An unresolved box at depth 10 fails the block. A leaf must have positive finite separation. For each block the program also checks that the sum of $4^{10-\mathrm{depth}}$ equals $32\cdot4^{10}$. All positioning tests in the search only choose a certificate to attempt. The same physical plane is used on both sides of any one test.

From local 8 to 3, 3 to 1, and 1 to the smallest possible matching coordinate $-1/4$ the step sizes are $1/16,1/64,1/128$ divided by $2^{\mathrm{level}}$. Spatial knots, cell lengths and trapezoid weights use exactly representable dyadics. The arithmetic below is part of the proof obligation for reproduction.

* Use finite IEEE binary64 nearest rounding with correctly rounded arithmetic and square root, gradual underflow, no excess precision, no reassociation and no fused contraction. Low and high endpoints for a rounded result $x$ are padded by $|x|2^{-50}+10^{-280}$ (or $2^{-49}$ in the second run). The normal rounding unit is $2^{-53}$. Allowing for the original operation and the rounded pad and endpoint still leaves positive slack, and near zero the floor dominates underflow. Extrema of rounded products use monotonicity. Sign changes and absolute maxima are exact. Squares include zero on a straddling interval. Inversions require positive lower endpoints. The program aborts on nonfinite inputs to its widening functions. We rely on the stated compiler and arithmetic behavior.
* For $0\le x\le64$ the exponential at $-x/128$ uses degree 16 with pad $5\cdot10^{-20}>2^{-17}/17!$, then seven interval squarings. $T$ is bounded between the downward padded one and one using $1-T<5\cdot10^{-42}$. The complex flow exponential uses degree 11 only with argument norm below $1/2$, with each coordinate padded by $1.1\cdot10^{-12}>2/(2^{12}12!)$. Trigonometric calls only select real test data or clamped samples.
* The two runs of [sweep.py](sweep.py) regenerate the cover from scratch. [Level 1](level1.json) verified 65,343 leaves, including 53,363 using (4)–(6). [Level 2](level2.json) verified 59,097 leaves, including 47,966 using that test, with twice the spatial resolution and twice the relative rounding pad. Both reached depth 7 and covered all twelve blocks. The printed minimum is a diagnostic for local separation tests in different coordinates. It is not uncertainty in $\sigma$.

Together with §2 this proves the upper endpoint subject to the stated reproducible arithmetic. Both calculations share code and the analytic argument. Independent mathematical and implementation review are requested, especially for the signed square, interpolation in the moment coordinate, Schur bounds and floating-point assumptions. The result covers this polynomial family and this linear continuous problem. It neither identifies a global maximizing profile nor bounds growth for general nonlinear three-dimensional flow.
