# Two area bounds for a first-order amplitude-robust global Rydberg CZ

Denis Titov · Problem 44 · 2026-12-22 UTC

## 1. Statement and scope

Use the Hamiltonian of [Problem 44](https://openrsi.foundation/openrsi-physics/#task-rydberg-robust-cz), with ideal blockade, a single complex drive, no detuning and only fixed local Z corrections. Let $A=\int_0^T |\Omega(t)|\,dt$. The following bounds apply to all integrable drives in this model, including arbitrary switching. Under the task amplitude cap, $T\ge A$.

* **Finite tolerances.** If every nominal output has Euclidean error at most $10^{-5}$ from its prescribed target and each of its two independent amplitude derivatives has norm at most $10^{-8}$, then $A>14.3187$.
* **Exact case.** With zero nominal errors and zero derivatives, $A>14.3187372$.

The finite theorem uses the task choice of local phase. It holds even on dropping the additional fidelity test. Neither theorem requires the segment limit, integrality or a pulse ansatz. A separate finite witness is provided for calibration. The two exclusions use the two small coefficient tables and the interval computation in **bounds.py** only.

The strategy is to vary the common coupling continuously. A short pulse gives an entire response with limited growth. At the two required couplings a robust return fixes several derivatives of this response. For each possible phase we exhibit a linear combination of the constraints too large to be supported by that growth and by unitarity. The close bound uses a shift in the **square** of the sampling coordinate and cancellation in the whole unsampled tail.

## 2. Reduction including the antisymmetric direction

Let $X(s)=(g(s),r(s))^t$ denote the final vector from $(1,0)^t$ under
$$
H(s,t)=\frac{s}{2}\begin{pmatrix}0&\Omega(t)\\ \overline{\Omega(t)}&0\end{pmatrix}.
$$
Set $s_j=\sqrt j$, for $j=1,2$, and use subscripts for evaluation there. At nominal drive the two-atom block reduces to this system at $s_2$ in the symmetric bright direction. More generally, in a neighbourhood of zero errors its final vector is
$$
\left(g(s),r(s)\frac{1+e_1}{s},r(s)\frac{1+e_2}{s}\right)^t,\qquad
s=\sqrt{(1+e_1)^2+(1+e_2)^2}.
$$
The direction is time independent. Varying both errors together gives the embedded $\sqrt2 X'_2$. Varying them with opposite signs gives a pure dark vector of norm $|r_2|$. Hence the finite assumptions imply
$$
\|X'_j\|\le 2\cdot10^{-8},\qquad |r_2|\le 2\cdot10^{-8}.
$$
Here the single-atom bound was relaxed. In the exact case both derivatives vanish.

Write $w_1=z=g_1/|g_1|$, $w_2=-z^2$. Replacing the drive by $-\overline\Omega$ conjugates the output at all real couplings and preserves the hypotheses. Thus it suffices to set $w_j(a)=-\exp(-ija)$, $0\le a\le\pi$. In the finite case $\eta_j=X_j-(w_j,0)^t$ satisfies
$$
\|\eta_j\|\le10^{-5},\quad
\Re(\overline w_j\eta_{g,j})=-\|\eta_j\|^2/2,\quad |\eta_{g,1}|\le10^{-10}.
$$
The last inequality follows because $g_1$ has the prescribed phase. In the exact case $\eta_j=0$.

Assume towards a contradiction $A\le 2B$, using $B=7.15935$ in the finite case and $7.1593686$ in the exact case. The ordered series makes $X$ entire, $g$ even, $r$ odd and $g(0)=1$. For complex $s$ the Hermitian part of the evolution generator has norm $|\Im s|\,|\Omega|/2$. Thus $\|X(s)\|\le e^{B|\Im s|}$, with equality to one in norm on the real axis. Write $J_dX=X^{(d)}/d!$. Expanding in an increment about a real coupling, each intervening real propagator is unitary. Integration of the product of $d$ factors $|\Omega|/2$ on the ordered simplex gives
$$
\|J_d X\|\le B^d/d!,\qquad \|J_2X\|<26,\quad \|J_3X\|<62.
$$
Comparing coefficients of orders two and three in $\|X(s+t)\|^2=1$ for real $s,t$ gives
$$
\Re(X^*J_2X)=-\|X'\|^2/2,\qquad
\Re(X^*J_3X)=-\Re((X')^*J_2X).
\tag{1}
$$

## 3. Sampling and the infinite tail

For $K=0$ or $1$ put $\lambda=\sqrt{s^2+K}$, $Y(t)=g(\sqrt{t^2-K})$. The power series for the even function $g$ removes both branch choices in $Y$. Since $|\Im\sqrt{t^2-K}|^2\le(\Im t)^2+K$, we have $|Y(t)|\le e^{B\sqrt K}e^{B|\Im t|}$. With $q_n=n\pi/B$,
$$
g(s)=\sum_{n=0}^\infty
\frac{(2-\delta_{n0})(-1)^n\lambda\sin(B\lambda)}
{B(\lambda^2-q_n^2)}Y(q_n).
\tag{2}
$$
For the odd response use $q_n=(n+1/2)\pi/B$, $K=0$, $\lambda=s$ and
$$
r(s)=\sum_{n=0}^\infty
\frac{2(-1)^n s\cos(Bs)}
{B(q_n^2-s^2)}r(q_n).
\tag{3}
$$
To see (2), integrate $Y(u)/[(u^2-\lambda^2)\sin(Bu)]$ on squares centred at zero with half-side $(k+1/2)\pi/B$. The numerator divided by the sine is uniformly bounded on the edges as $k\to\infty$. The integral is $O(1/k)$. Add the residues at $\pm\lambda$ and pair the lattice residues, counting zero once. For (3) integrate $r(u)/[(u^2-s^2)\cos(Bu)]$ with half-side $k\pi/B$. Both series converge normally on compact sets after removing singularities, by the paired $O(n^{-2})$ bound. Values and jets follow by analytic continuation. For (2) with $K=1$, the first three samples may have imaginary argument in $g$ and cost at most $e^B$ each. All later arguments are real since $B<3\pi$. All samples in the other two formulas cost at most one.

Here and below the **cost** of a complex linear functional is an upper bound on its absolute value. For a sum of jets at several sites, combine their complex coefficients at each sample before taking absolute values. Compute samples $0$ through $N$ inclusively by (2) or (3). For the rest, put $W=\sin(B\lambda)$ or $\cos(Bs)$, respectively, and $\delta=0$ or $1/2$. Expand in $\lambda^2/q_n^2$. For each $p=1,3,\ldots,35$ charge the cost
$$
\frac{2}{B}\left(\frac B\pi\right)^{p+1}
\zeta(p+1,N+1+\delta)\,
\left|\mathcal L(\lambda^p W)\right|.
\tag{4}
$$
Indeed for each $n>N$ the sign and sample factor are shared across sites and derivatives. After applying $\mathcal L$ we take absolute values and sum the inverse powers. This is why cancellations across sites survive. The zeta here is the Hurwitz zeta.

On $|s-x|=1/4$ at a nonnegative real site $x$, let $R=\sqrt{(x+1/4)^2+K}$, $\rho=RB/(\pi N)$. Then $|\lambda|\le R$ and $|\Im\sqrt{s^2+K}|\le|\Im s|$, by squaring and using $|s^2+K|\le|s|^2+K$. The relevant products are analytic even where a square root vanishes. The remaining geometric series begins with the power $36$ of $\lambda/q_n$ after extracting $\lambda W/q_n^2$. Since $\sum_{n>N}n^{-2}\le1/N$, charge each jet coefficient $b$ of order $d$ a further
$$
|b|4^d\,\frac{2R}{B}e^{B/4}\left(\frac B\pi\right)^2
\frac{\rho^{36}}{N(1-\rho^2)}.
\tag{5}
$$
This is Cauchy's coefficient bound. The code requires $\rho<1/2$ everywhere. It generates direct jets by dividing Taylor polynomials through degree three, then multiplies successively by $s^2+K$ for (4).


## 4. Four auxiliary bounds for finite tolerances

We will need the following inequalities only at $B=7.15935$. All displayed decimals in the proof are exact rationals.
$$
\begin{aligned}
 |J_2r_1|&<2.5,\\
 |-2.1115J_2r_1-0.6584J_3r_1|&<1.9,\\
 |J_2g_2-0.15709-13.65702w_1+14.41502w_2|&<4.5,\\
 |2.1009J_2g_2-0.4851J_3g_2-0.15364-28.46882w_1+28.44311w_2|&<0.85 .
\end{aligned}\tag{6}
$$
Here $J_dr_j$ denotes $(J_dr)(s_j)$, with the same convention for $g$. For reproducibility, use the following integer rows in order and divide by $10^5$.

~~~text
-1314488 -277562  1191193 -180690   147705  25738 -8290  5200 -3472  2115
 2896079  960756 -2972020  348738   126109 -25846  6881 -3962  2514 -1479
 1365702  209263 -1441502  337535
 2846882  348230 -2844311  861789
~~~

From the combination of second and third jets in each row of (6) subtract the corresponding linear combination of $F_1,F'_1,F_2,F'_2$, followed in the first two rows by $F$ at $0.32,2.09,2.66,3.14,3.59,4.04$. Take $F=r$ for the first two, $F=g$ otherwise. In the last two rows also subtract the indicated constant times $g(0)$, respectively $0.15709$ and $0.15364$. Bound the resulting functional by Section 3 with $K=0,N=80$. To replace values and first derivatives by their targets, add the absolute coefficients times $10^{-5}$ and $2\cdot10^{-8}$ respectively. Charge each extra site its absolute coefficient. The resulting upper bounds are less than $2.229,1.861,4.383,0.817$ respectively, as can be checked in **auxiliaries()**. This procedure uses no assumption on the phases of the samples.

## 5. Linear inequalities at a phase node

A node at angle $\alpha$ provides complex coefficients $c,v_j,p_j$, real $h_j,l_j$, and extra real sites $x$ with complex weights $b_x$. For a scalar or vector $F$ put $H_j(F)=h_jJ_2F_j+l_jJ_3F_j$ and $M_j=26|h_j|+62|l_j|$. Define
$$
\begin{aligned}
 L_\alpha(g)&=cg(0)+\sum_{j=1}^2
 \left[v_jg_j+p_jg'_j+\overline{w_j(\alpha)}H_j(g)\right]
 +\sum_x b_xg(x),\\
 P_\alpha&=\Re\left(c+\sum_{j=1}^2 v_jw_j(\alpha)\right).
\end{aligned}
$$
The real part of $L_\alpha$ is at most the cost from Section 3 with $K=1$, denoted by $C_\alpha$. Every extra site costs at most $|b_x|$ on the lower side, since $|g(x)|\le1$. For the actual phase $a$, first evaluate the main constraints with $w_j(a)$ replacing $w_j(\alpha)$ on both lines. In the exact case (1) implies zero discrepancy. Section 6 handles the change of phase.

For the finite case suppress $j$ and write $w=w_j(a)$ and $H=H_j$. We need a lower bound for
$$
\Re\left(vg+pg'+\bar w H(g)-vw\right)
=\Re\left(v\eta_g+pg'-\bar\eta_g H(g)-\bar r H(r)+X^*H(X)\right).
$$
By (1), the terms with $p$ and $X^*H(X)$ lose at most
$2\cdot10^{-8}|p|+10^{-10}|h|+52\cdot10^{-8}|l|$.
Write $\eta_g=w(\sigma+i\tau)$ with $\sigma,\tau$ real. Pay $10^{-10}(|v|+M)$ for $\sigma$, using Section 2. Thus in both sectors the common error allowance is
$$
E_0=10^{-10}(|v|+M)+2\cdot10^{-8}|p|+10^{-10}|h|+52\cdot10^{-8}|l|.
$$

**Sector one.** Here $\tau=0$. Put $t=-l/0.6584$, $U=h+2.1115t$. The first two rows of (6) bound $|H(r)|$ by $1.9|t|+2.5|U|$. The full allowance in this sector is
$$
E_1=E_0+10^{-5}(1.9|t|+2.5|U|).
$$

**Sector two.** Charge $2\cdot10^{-8}M$ for the dark-direction bound on $|r|$. The residual tangential term equals
$-\tau\Im(vw+\bar w H(g))$, with $|\tau|\le10^{-5}$. Put
$$
 t=-l/0.4851,\quad U=h-2.1009t,\quad
 f=0.15364t+0.15709U,\quad b=28.46882t+13.65702U.
$$
By (6), $H(g)$ differs from $f+bw_1(a)$ plus a real multiple of $w_2(a)$ by at most $0.85|t|+4.5|U|$. The real multiple disappears upon taking the indicated imaginary part. At a node use
$$
E_2=E_0+2\cdot10^{-8}M+
10^{-5}\left(0.85|t|+4.5|U|+
\left|\Im\left(vw_2(\alpha)+\overline{w_2(\alpha)}(f+bw_1(\alpha))\right)\right|\right).
$$
Add $S_\alpha|a-\alpha|$ with $S_\alpha=10^{-5}(2|v|+2|f|+|b|)$, since the quotient $w_1/w_2$ has angular frequency one. For exact data use $E_1=E_2=S_\alpha=0$.

## 6. Covering every phase

Define the node margin $m_\alpha=P_\alpha-C_\alpha-\sum_x|b_x|-E_1-E_2$. The same definition applies at the next node $\beta$, whose coefficients and sampling truncation may differ. Take $a=(1-\theta)\alpha+\theta\beta$ and $\Delta=\beta-\alpha>0$. For either node the missing terms in the lower estimate for $\Re L$ are, with the coefficients of that node,
$$
\Re\sum_j\left[v_j(w_j(a)-w_j(\alpha))
 +(\overline{w_j(\alpha)}-\overline{w_j(a)})H_j(g)\right]
\tag{7}
$$
and the analogous expression at $\beta$. We combine the two real inequalities with weights $1-\theta,\theta$. In (7), for each of $v_j,h_j,l_j$, let $s,t$ denote its successive values. The common multiplier has absolute value bounded by $K'=1,26,62$ respectively. The jets belong to the **same** hypothetical pulse in both inequalities. Taylor expansion of the two endpoint exponentials about $a$ bounds the combined loss by
$$
 K'\left(\frac{D|s-t|}{4}+\frac{D^2\max(|s|,|t|)}8\right),\qquad D=j\Delta .
$$
Indeed the linear term has factor $D\theta(1-\theta)$ times the difference of coefficients, and the second-order remainders total at most $D^2\theta(1-\theta)\max(|s|,|t|)/2$ before multiplying by $K'$. This estimate works for conjugate exponentials too. Let $I$ be the sum of the six bounds. A necessary condition for a pulse is therefore
$$
(1-\theta)(m_\alpha-S_\alpha\Delta-I)
+\theta(m_\beta-S_\beta\Delta-I)\le0.
$$
The certificate contradicts this on every interval by checking both parentheses strictly positive. There is no interpolation of a numerical optimum.

## 7. Data layout, arithmetic and conclusion

Each line of nodes in **finite.json** or **exact.json** encodes an array $[i,N,u,e]$. The angle is $i/10^{11}$. Divide the fourteen integers of $u$ by $10^{15}$. Each successive six-tuple $(x,y,d,f,h,l)$ gives $v=x-iy$, $p=d-if$, $h,l$ in its sector. The last two numbers give $c=x-iy$. Each extra triple $(k,x,y)$ in $e$ gives the real site $k/10^7$ with coefficient $(x+iy)/10^{15}$. All integers are read directly. The coefficient tables may be treated as arbitrary input to the verification.

Run **python bounds.py** with python-flint 0.8.0. The script evaluates real and complex balls at 160 bits with outward error bounds, including the Hurwitz sums. Undecided comparisons in the required tests fail. The float conversions in diagnostic printing do not participate in any pass condition. The phase endpoints start at zero, increase strictly, and cover beyond $\pi$.

| Data | $2B$ | Intervals | Both parentheses on every interval exceed |
| --- | ---: | ---: | ---: |
| finite | 14.3187 | 113 | $10^{-6}$ |
| exact | 14.3187372 | 151 | $10^{-8}$ |

Thus each assumed upper bound on $A$ leads to a contradiction. These are strict inequalities for individual drives. Without an attainment argument the corresponding lower bounds for infima are non-strict. The two upper comparisons in the accompanying review are separate from this proof.

