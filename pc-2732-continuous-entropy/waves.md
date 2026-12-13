# One entropy and the oscillations of Chen, Vasseur and Yu

**PC-2732 · Denis Titov, Independent researcher**

## 1. What is tested

We test the actual frequency-separated iteration in Sections 3–6 of [Chen, Vasseur and Yu (CVY), arXiv:2407.02927v1](https://arxiv.org/pdf/2407.02927v1), in a genuinely nonlinear small chart as in their Section 7, for either choice of phase. This argument is independent of the [all-entropy theorem](uniqueness.md).

**Claim.** In such a chart neither limit of the construction can satisfy the inequality for even one $C^2$ strictly convex entropy on an open time interval. We use the bounds and the fixed second oscillation of that construction, specified below. This is a test of the CVY profiles, not a theorem for arbitrary continuous solutions subject to one fixed entropy. In the all-pair question, pairs need only be differentiable because that quantifier includes the smooth pairs.

Use the constant around which the waves are built as reference, translating the state if necessary. Work where the two characteristic speeds $\lambda_i$ are distinct and both $D\lambda_i r_i$ are nonzero. At a state $v$, let $r_i$ be the right eigenvectors with dual rows $\ell_i$, and set
$$
 A=Df(v),\qquad b_i(v)=D^2f(v)[r_i,r_i].
$$
The two columns $b_i$ are independent, and each frozen second corrector $B_i$ in CVY (3.18a) has a nonzero component transverse to $r_i$. These open conditions hold on sufficiently small charts of the construction. At the reference state the first follows from CVY Lemma 2.1, and the second from the nonzero transverse curvature term of their (2.8)–(2.10). Equivalently, in the polynomial example at zero use the unnormalized directions $(1,1),(-1,1)$ and the columns $(1,-1),(-1,-1)$. For either reference direction the component of the self-corrector on the other eigenspace is nonzero, independently of an added kernel component. We work near the reference with the fixed correctors. Genuine nonlinearity is required at the zoom state. In the polynomial case the actual solution values must stay off $b=0$.

If strict convexity is in the chord sense, its $C^2$ entropy Hessian is still positive definite here. In the Riemann chart let $h_1=D^2\eta[U_w,U_w]$, $h_2=D^2\eta[U_z,U_z]$. Both are nonnegative and the mixed term is zero. With $U_{ij}=\sum_k\Gamma^k_{ij}U_k$, differentiating these formulas gives
$$
 \partial_z h_1=\Gamma^1_{12}h_1-\Gamma^2_{11}h_2 .
$$
For $C^2$ entropies this follows distributionally by commuting the two derivatives of $D\eta(U)$ and then on every coordinate line by continuity. The coefficient of $h_2$ has strict sign by curvature. If $h_1$ vanished at a point, the integrating factor and nonnegativity would give $h_1=h_2=0$ on a one-sided transverse segment. The gradient would be constant there, contradicting strict convexity on a ball. Interchange the indices for the other direction.

## 2. An active small-scale wave

Use $L_n$ for the CVY frequency $\lambda_n$, $F_n=C r^{2n}$ for their error budget, $0<r<1$, and $c_q>0$ for the lower error fraction. We write $\varepsilon_n=\sqrt{F_n}$. The estimates used are (3.6)–(3.12), (3.18), (3.19), (3.26)–(3.29), (4.1), (5.1)–(5.6), and Section 5.5 of CVY. In particular
$$
 L_{n+1}\gtrsim L_n^5,\qquad \delta_n L_n=O(F_n),\qquad
 c_q F_n\le E_{n,i}\le F_n,\qquad
 |\nabla u_n|+|\nabla E_{n,i}|\lesssim L_n .
$$
We use their shrinking local mollifiers. Amplitudes $a_{n+1,i}=O(\varepsilon_n)$ have derivatives $O(L_n/\varepsilon_n)$. Every fixed exponential in $n$ is dominated by every positive power of $L_n$.

In every open cylinder there is a compact subcylinder with a sequence of points and indices tending to infinity where at least one amplitude is $\ge c\,\varepsilon_n$ for some $c>0$. Otherwise both amplitudes are $o(\varepsilon_n)$ locally uniformly. Then the error update (3.26) gives locally
$$
 E_{n+1,i}=E_{n,i}^{\delta_n}+o(F_n).
 \tag{1}
$$
Indeed the amplitude-square terms, including the bounded oscillatory factors, are $o(F_n)$. In (3.27) the flux mollifier commutator is $O((\delta_n L_n)^2)$ by Taylor cancellation. To detail the other remainder, insert the preceding derivative bounds in the **undifferentiated** estimate for $W_{n+1}$ of Section 3.8. Terms bearing $1/L_n$ or a frequency ratio are $o(F_n)$ by fifth-power separation, including those with $\nabla a$. The remaining terms are bounded by a constant times $|a|^2+|a|^3$ for the sum of the two amplitude magnitudes $|a|$. The same conclusion follows directly from (3.13), (3.16), (3.20)–(3.23) and Appendix A. The frozen column inverse is fixed. Now choose a fixed integer $m$ with $r^{2m}<c_q/2$. Iterate (1) on a slightly smaller compact cylinder. The sum of the next $m$ mollifier radii tends to zero. The lower bound at step $n$ forces $E_{n+m,i}\ge c_q F_n-o(F_n)$, contradicting its upper bound. This use of the actual remainder avoids assuming that the cutoff in (4.1) is always active.

Set $L=L_{n+1}$ and $\varepsilon=\varepsilon_n$. At most two adjacent speed bins for a family are active, their centres $j/L_n$ differ from the frozen local speed by $O(1/L_n)$, and their real weights have squared sum one. Adjust the time coordinate of the chosen point by at most $2\pi L_n/L$ so the magnitude of the weighted complex sum of the active phases for the selected family is at least $1-o(1)$. For fixed weights the squared magnitude averages to one over that beat period, even if the weights have different signs. The change in weights is $O(L_n^3/L)$ by (3.9), and the amplitude change is $o(\varepsilon)$. The common temporal phase does not affect the magnitude. Pass to a subsequence, retaining the same selected family. Call the resulting centres $(t_n,x_n)$ and put $v_n=u_n^{\delta_n}(t_n,x_n)\to v$ in the chart.

## 3. The weak expansion through second order

Use zoom coordinates $(\tau,y)=L(t-t_n,x-x_n)$ and denote the final solution evaluated there by $u^{[n]}$. These coordinates exhaust the plane inside any proposed admissibility cylinder. Put $\lambda_{i,n}=\lambda_i(v_n)$, $\xi_{i,n}=y-\lambda_{i,n}\tau$ and let $m_{i,n}$ be the complex sum of the bin phases at the centre, including their weights and the factor $a_{n+1,i}/\varepsilon$. Pass to limits $m_i$. For a selected index $i$, $m_i\ne0$.

With $\xi_i=y-\lambda_i(v)\tau$ the expansion we need is
$$
 V_n=\frac{u^{[n]}-v_n}{\varepsilon}=O(1),\qquad
 \frac{u^{[n]}-v_n-\varepsilon W_n}{\varepsilon^2}
 \ \longrightarrow\ P\quad\text{in distributions},
 \tag{2}
$$
$$
 W_n=\sum_k r_k(v_n)\operatorname{Re}(m_{k,n}e^{\mathrm i\xi_{k,n}}),\qquad
 P=-\tfrac14\sum_k B_k\operatorname{Re}(m_k^2 e^{2\mathrm i\xi_k})
       +P_{\rm mix}.
$$
Here $P_{\rm mix}$ has only a sum phase $\xi_++\xi_-$, whose speed is the arithmetic mean. Its coefficient will not be needed.

To verify (2), first stop at step $n+1$. The background changes by $O(L_n/L)$ on compact zoom sets. In (3.11) differentiation of the slow factors costs $O((L_n^2\varepsilon+L_n/\varepsilon)/L)$. Freezing those factors costs the same order there. Replacing the bin speeds within the zoom by the exact local speed costs $O(\varepsilon/L_n)$. All are $o(F_n)$. In (3.18a) the $y$-oscillation at twice the frequency differentiates the sine with factor $2L$, giving $-1/4$. The diagonal and ordered adjacent terms combine to give the square of the complex sum. The difference-phase terms have no fast spatial derivative. Differentiating their coefficients costs at most an additional $O(L_n)$ factor from inverse bin gaps, still negligible by separation. The cross-family terms in (3.18b) have only the sum phase at this order. This gives the expansion uniformly on compact zoom sets at this step, with convergent coefficients in the second term.

For the infinite tail, each later step $j+1$ adds a spatial derivative with primitive bounded by $C(\sqrt{F_j}+L_j F_j)/L_{j+1}$, directly from (3.11), (3.18) and bounded overlap. Unroll the subsequent convolutions. Pairing with a compact zoom test costs at most $C_{\rm test} L$ times the sum of those primitive bounds over $j\ge n+1$, hence $o(F_n)$. The tail mollifications of $u_{n+1}$ move the zoom argument by $O(L\sum_{j\ge n+1}\delta_j)=O(F_n)$. In its uniform expansion the leading wave has zoom derivative $O(\varepsilon)$ and the second wave $O(F_n)$, so this also changes the expansion by $o(F_n)$. The uniform bound on $V_n$ follows from (5.4), geometric summability and the smoothing errors. Importantly, this argument discards **no** quadratic moments of the tail.

## 4. The two unknown variances cannot repair the entropy inequality

All matrices now refer to $v$ unless indexed. Pass to bounded weak-star limits $M_k$ of $(\ell_k V_n)^2$. The mixed product tends to the product of the two leading real waves. Here is a direct compensated compactness argument. The two scalar rows
$$
 \left(\ell_k V_n,\ \ell_k\frac{f(u^{[n]})-f(v_n)}{\varepsilon}\right)
$$
are divergence free, and each second component is $\lambda_k\ell_k V_n+o(1)$ uniformly on compact sets. Their determinant converges distributionally to that of the limiting rows. Indeed a stream potential of the first row normalized at a point is locally uniformly Lipschitz, hence converges locally uniformly along a subsequence. Integrate the determinant by parts against the second divergence-free row. The nonzero speed gap gives the asserted product convergence. In particular this mixed moment has no pure twice-frequency wave.

In the second-order expansion of the equations, $W_n$ solves the exact frozen linear system at $v_n$. Subtract it before passing to the limit. Writing $W_i^0=\operatorname{Re}(m_i e^{\mathrm i\xi_i})$, we obtain
$$
 (\partial_\tau+A\partial_y)P+
 \partial_y\left(\tfrac12\sum_k b_k M_k+
 D^2f[r_+,r_-] W_+^0 W_-^0\right)=0. \tag{3}
$$
Since $[b_+,b_-]$ is invertible, the $M_k$ are finite sums of waves of spatial frequency two, with speeds $\lambda_+,\lambda_-$ and their mean, plus bounded functions of $\tau$ alone. This follows by integrating (3) in $y$. The difference phase in the product has zero spatial derivative. There is no assumption of microscopic periodicity of the actual solution.

For a selected $i$ with $m_i\ne0$, let $c_k$ be the complex coefficient multiplying $e^{2\mathrm i\xi_i}$ in $M_k$, in the convention $\operatorname{Re}(c_k e^{2\mathrm i\xi_i})$. Then
$$
 \tfrac12\sum_k b_k c_k=\tfrac14 m_i^2(A-\lambda_i I)B_i. \tag{4}
$$
The right side is nonzero and killed by $\ell_i$. If $c_j=0$ for the opposite family $j$, projection by $\ell_i$ would give $c_i=0$ since $\ell_i b_i=D\lambda_i\,r_i\ne0$. This is impossible. Thus **the opposite variance has a nonzero wave at the selected speed**.

Assume a single strictly convex $C^2$ entropy inequality. Subtract its affine tangent at $v_n$ using the exact conservation laws. Divide by $\varepsilon^2$ in the zoom. The Hessian has zero mixed entry on the eigenvectors and the relative flux Hessian is $D^2\eta\,Df$ at the base point. The limiting inequality is
$$
 \sum_k H_k(\partial_\tau+\lambda_k\partial_y)M_k\le0,\qquad
 H_k=D^2\eta(v)[r_k,r_k]>0 . \tag{5}
$$
The coefficient of the pure selected mode in (5) is $2\mathrm i H_j(\lambda_j-\lambda_i)c_j\ne0$. A bounded function of time left by the integration in (3) cannot compensate such a mode on the whole plane. In detail the left side of (5) is periodic in $y$ and is a nonpositive measure if (5) holds. Work on one period, equivalently by a smooth partition into translates. Its zero Fourier mode is the derivative of a bounded function, so its total variation over all time on a period is finite. Every spatial Fourier coefficient must then be a finite measure in time. But the frequency-two coefficient is a trigonometric sum of three distinct time frequencies with a nonzero coefficient. Its mean squared modulus is strictly positive by integrating the cross terms, so its absolute integral is infinite. This contradiction works locally in any proposed interval since the zoom limit is defined on the entire plane. $\square$

The argument tests the nonzero transverse self-corrector of CVY, including their specific choice of oscillatory phases and scale hierarchy. It does not infer admissibility or inadmissibility merely from the low regularity of a function. [The range argument](range.md) extends this test to a single differentiable strictly convex entropy under CVY (5.6) and the scale conditions of Section 5.5. The impossibility for the entire class of differentiable convex pairs follows independently from the smooth subset in [the main theorem](uniqueness.md).
