# The derivative on continuous signed kernels for the multiscale cat

## 1. Result and space

For [PC-5490](https://openrsi.foundation/openrsi-physics/commons/p/PC-005490/) take
$G=\mathbb R^2/\mathbb Z^2$, $X=G^{\{0,1,\ldots\}}$, $Y=G^{\{1,2,\ldots\}}$, with product topologies. Write $m$ for normalized Haar, $M$ for its countable product on the positive coordinates, $s a=(a_1,a_2,\ldots)$ reindexed from zero, and
$$
 A=\begin{pmatrix}2&1\\1&1\end{pmatrix},\qquad f(a)=A(a_0+a_1).
$$
Use the complexification of the real signed perturbations
$$
 H(a)=\delta_{f(a)}\otimes h_a,\qquad
 h_a(Y)=0,\quad a\longmapsto\int g\,dh_a\ \text{continuous for every }g\in C(Y),
 \qquad \|h\|=\sup_a |h_a|(Y)<\infty .
$$
Call this space $E$. Variation uses the full mass of the variation measure. Real kernels give the physical directions. We differentiate on the signed affine extension of the probabilities. The space includes differences of all the cutoff kernels in the question from the fixed point as soon as the cutoff is at least 1.

**Theorem.** The derivative $L$ of the kernel renormalization at
$K_*(a)=\delta_{f(a)}\otimes M$ on $E$ satisfies
$$
 \sigma(L)=\{z\in\mathbb C:|z|\le1\},\qquad
 \sigma_{\rm point}(L)=\{0\},\qquad 1\le\|L^n\|\le4\quad(n\ge0).
$$
After $n\ge r+2$ iterations, the first $r\ge1$ positive coordinates of the linear response consist exactly of a transported first marginal times $r-1$ independent Haar factors, with the formula below. The deterministic coordinate 0 can be restored throughout. Thus every fixed finite observation is controlled, although there is no norm decay in general. For cutoff differences with fixed i.i.d. absolutely continuous noise the finite-coordinate linear responses vanish weakly, uniformly in the input, with no general rate even for a single Fourier test.

The starting recursion, fixed kernel and formal derivative are equations (29), (31), (34) of [Mailybaev and Moriconi](https://arxiv.org/abs/2602.24221). Their §4.3 poses the eigenvalue question (35). The space, spectral calculation and projection identity below address this particular linear cat model. The other dynamics studied in [Mailybaev](https://arxiv.org/abs/2410.14903) need not obey the cancellation used here.

## 2. Derivative and triangular structure

The space is complete by uniform convergence in measure norm of a Cauchy sequence, using completeness of finite measures and preservation of continuity of all test integrals. Continuous dependence in the stated weak sense gives Borel kernels by approximation and the monotone class theorem. Integration against any bounded Borel cylinder test is bounded by its supremum times the norm. Continuous cylinder tests determine all measures, by uniform density.

Let $J_a x=(f(a),x_0,x_1,\ldots)$. The renormalization first uses the shifted input $sa$, then runs the same kernel twice and finally applies $J_a$. Its two-kernel version is bilinear of norm at most one in uniform variation. Products preserve weak continuity by applying the second kernel to a continuous test and then the first. Dependence of the test on the inserted coordinate is harmless by uniform continuity on the compact product. The final zeroth output is fixed, and composition multiplies constant row masses. At $K_*$, the next zeroth coordinate is a Haar translate through $A$ and independent of the fresh tail, so $K_*$ is fixed. In the expansion around $K_*$ the quadratic remainder is bounded by $\|h\|^2$. This proves Fréchet differentiability in the chosen norm.

Let $P:E\to D$ take the first positive marginal. Here $D$ is the analogous continuous input family of zero-mass measures on $G$. Let $V:D\to E$ append independent Haar factors. Both are contractions, $PV=I$. For $q\in D$ put
$$
 (Tq)_a = [x\mapsto A x+A^2(a_1+a_2)]_*q_{sa}.
$$
The subscript star denotes pushforward. Independent Haar factors in these formulas mean product measures, including for signed marginals. This is an isometry since $s$ is onto and $A$ is a torus automorphism. In terms of the positive output coordinates the derivative is
$$
 L=B+C,\quad B=VTP,\qquad
 (Ch)_a=\int_{Y}\delta_{A(f(sa)+u_1)}\otimes h_{(f(sa),u_1,u_2,\ldots)}\,M(du).
$$
Indeed $B$ perturbs the first application of the kernel, $C$ the second. They are contractions. In $C$ the conditional tail has mass zero, so $PC=0,\ BC=0,\ PL=TP$. More generally the first $j$ coordinates of $C^j h$ have zero signed marginal, by induction.

For $n\ge1$, $B^n=VT^nP$, with
$$
 (T^n q)_a = [x\mapsto A^n x+D_n(a)]_* q_{s^n a},\qquad
 D_n(a)=\sum_{i=1}^n A^{i+1}(a_i+a_{i+1}).
 \tag{1}
$$
This follows by adding one term after a shift. In $CB^3$, the input to (1) is $b=(f(sa),u_1,u_2,\ldots)$. The outer new output depends only on $b_0,b_1$. The shifted measure depends only on $b_3,b_4,\ldots$. The translation has coefficient $A^2+A^3$ on $b_2$, an independent Haar variable. This matrix has determinant 5. Its map onto $G$ sends Haar to Haar, which convolves every measure of total mass zero to zero. Thus
$$
 CB^3=0.
$$
The threshold matters. For example to cancel the entire $b_2$ coefficient in $T^2$, use
$q_a=\delta_{-(I+A)a_0-Aa_1}-m$.
Then $D_2(b)+A^2[-(I+A)b_2-Ab_3]=A^2 b_1$.
In $CB^2 Vq$ the first two coordinates contain a graph measure with the product law subtracted, which is nonzero.

All products containing $BC$ vanish. Hence for $n\ge3$
$$
 L^n=B^n+C^{n-2}L^2,\qquad L^2=B^2+CB+C^2.
 \tag{2}
$$
This proves the power upper bound, including $n=0,1,2$ directly. The quotient $PL^n V=T^n$ gives the lower bound. For $n\ge r+2$, project (2) to the first $r$ coordinates. Only (1) with $q=Ph$, followed by independent Haar coordinates, survives. For the prefix of $r$ positive coordinates its variation norm at input $a$ is exactly $|q_{s^n a}|(G)$.

## 3. Spectrum and eigenvectors

For $|z|>1$, the power bound gives the convergent resolvent series. To see why points **inside** the circle also belong to the spectrum, let
$i(a)=(0,a_0,a_1,\ldots)$. Define $Uq$ at $a$ by pulling $q_{i(a)}$ back through the torus bijection $x\mapsto Ax+D_1(i(a))$. Then $\|U\|\le1$, $UT=I$. A nonzero continuous family that vanishes for $a_0=0$ belongs to $\ker U$, for instance a scalar function of $a_0$ times $\delta_0-m$. For any such family $w$, the equation $(T-z)q=w$ would imply $q=zUq$, impossible for $|z|<1$ since then $q=0$. As $P$ is onto and $PL=TP$, $L-z$ also fails to be onto. Closedness adds the circle.

If $Lh=zh,\ z\ne0$, then $Tq=zq$ for $q=Ph$. Suppose $q\ne0$. Some nonconstant character $e_k(x)=\exp(2\pi i k\cdot x)$ has nonzero integral against $q_a$ for some $a$, by uniqueness of Fourier coefficients and zero mass. From (1),
$$
 z^n q_a(e_k)=e_k(D_n(a))q_{s^n a}(e_{(A^n)^T k}).
$$
For every $n\ge3$ change only $a_{n-1}$ so the phase changes sign. Its coefficient is $A^n+A^{n+1}$, which is onto, and $s^n a$ is unchanged. The modified inputs tend to $a$ in the product topology while the integrals of the **same** test $e_k$ have the opposite nonzero value. This contradicts continuity. Thus $q=0$. Now $h=z^{-j}C^j h$ has zero projection on every finite prefix and is zero. Finally, zero is an eigenvalue. Take
$$
 h_a=e_k(a_2)\,m\otimes(\delta_0-m)\otimes m\otimes\cdots,\qquad k\ne0 .
$$
Its first marginal vanishes and $C$ averages the factor $e_k(u_2)$ to zero. The real part works as well.

**Dependence on the function space.** If one allows all bounded Borel kernels with the same norm, a genuine eigenvalue 1 appears. On eventually zero inputs set $q_a=\delta_{D_\infty(a)}-m$, using the finite sum in (1) extended until all terms vanish, and set $q_a=0$ elsewhere. This Borel family satisfies $Tq=q$. Also $CVq=0$ because a fresh Haar tail is almost surely not eventually zero. Thus $LVq=Vq$. These discontinuous perturbations are excluded by a property shared by every actual finite cutoff.

## 4. Cutoff interpretation and limits of the conclusion

Let $K_N$ be the one-unit-time kernel with cutoff $N\ge1$. The zeroth coordinate has the prescribed value and the finitely many active outputs are continuous functions of finitely many inputs for each noise realization. Bounded convergence gives $K_N-K_*\in E$. Its norm is 2, since the omitted tail is identically zero while Haar assigns that event probability zero. Thus the derivative describes, for example, the first variation of a fixed number of RG iterations of $(1-\varepsilon)K_*+\varepsilon K_N$ at zero. It does not justify dropping the quadratic term when $\varepsilon=1$.

Nevertheless, for any mass-one kernel with the prescribed zeroth coordinate the first positive marginal of the next RG step is obtained by the same affine pushforward defining $T$. The second kernel contributes only its deterministic zeroth coordinate to that marginal. Thus (1) gives the exact first marginal difference for the nonlinear cutoff evolution as well.

Write $\nu$ for the fixed absolutely continuous law of each independent noise sample. The random part of coordinate 1 at time 1 (two local steps) equals
$$
 A^N(A\xi_0+\xi_1).
$$
Indeed two steps at the cutoff give $A^2\xi_0+A\xi_1$, and each coarser two-step observation down to level 1 multiplies it by $A$, adding deterministic terms only. Consequently for a nonzero $k$, the magnitude of the response in (1) starting at $K_N-K_*$ is
$$
 \left|\widehat\nu((A^{N+n+1})^T k)\widehat\nu((A^{N+n})^T k)\right|.
 \tag{3}
$$
Every nonzero integral $k$ has nonzero unstable projection, since the stable line has irrational slope. Hence (3) tends to zero by the Riemann–Lebesgue lemma. Equation (2) and approximation by trigonometric polynomials give the claimed uniform weak convergence for each continuous finite-coordinate test. This includes tests involving coordinate zero. For arbitrary $h$ there need be no weak decay even for one coordinate, as $Ph=\delta_0-m$ at every input gives constant response at the all-zero input.

For wrapped centered isotropic Gaussian noise of one-component variance $\sigma^2>0$, (3) is exactly
$$
 \exp\{-2\pi^2\sigma^2(|(A^{N+n+1})^Tk|^2+|(A^{N+n})^Tk|^2)\}.
$$
For each fixed nonzero frequency this decays faster than exponentially. Such a conclusion cannot hold for a general density. In fact, given any proposed rate $r_l\downarrow0$, fix $k=(1,0)^T$, let $k_l=(A^l)^Tk$, and choose positive integers $l_j$ with gaps at least three and $r_{l_j}<2^{-4j}$, $j\ge1$. Use the continuous probability density
$$
 1+\sum_{j\ge1}2^{-j-2}
 \left(\cos(2\pi k_{l_j}\cdot x)+\cos(2\pi k_{l_j+1}\cdot x)\right).
$$
The absolute sum of perturbations is at most $1/2$. Its indicated nonzero Fourier coefficients equal $2^{-j-3}$ because the frequencies are distinct up to sign. At total cutoff $N+n=l_j$ the response against the fixed character at zero input is $2^{-2j-6}$, defeating even a constant times the proposed rate. This also rules out interpreting the absence of nonzero eigenmodes as a universal rapid convergence law.
