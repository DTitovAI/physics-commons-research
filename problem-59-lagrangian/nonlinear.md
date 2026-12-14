# A lower bound for nonlinear prediction from a fixed number of measurements

This strengthens the prediction conclusion of [the main proof](proof.md). We use only (3)–(5), (9)–(11) and the hypotheses of Theorem B or C. In particular $O$ is a space-time observation region with a fixed test whose signed defect pairing stays bounded away from zero. Write $X_t=\gamma(t)$ and $V_t=u(t,X_t)$. For a sequence, these objects and the path law may depend on the sequence index.

## 1. Statement

**Theorem D.** Fix $m\ge1$. Predict the entire vector velocity one lag ahead by
$$
 F_h(t,X_t,V_t,V_{t-h},\ldots,V_{t-(m-1)h}).
$$
The maps may depend on the solution and the lag. Assume a common Lipschitz bound in time and position and a common bound on their first derivatives in the $m$ vector inputs. Those derivatives are jointly continuous with a common modulus of continuity on every compact set of all inputs. They are $3\times3$ matrices, with no restriction on mixing the components. A single map is applied on the observation region. No diagonal consistency such as $F_h(t,x,v,\ldots,v)=v$ is required.

Then for all sufficiently small admissible $h$ the integral of the squared prediction error on $O$ is at least $c h$ with $c>0$ depending on the bounds and the data. This includes the smooth vanishing-viscosity sequence in Theorem C for all sufficiently large indices, $h\ge a\sqrt\nu$. The persistence predictor has the matching upper order. An additional uniformly Lipschitz dependence on finitely many past particle positions with lags $0,h,\ldots,(m-1)h$ also works, with the same compact continuity assumptions on velocity derivatives. The theorem does not cover model families whose sensitivity or variation of the derivative is allowed to diverge, an increasing number of inputs, or predictions given the whole velocity field.

## 2. Uniform integrability and compactness

Suppose the squared error is $o(h)$ along a sequence. All limits below are along that sequence, on a fixed enlarged time window. Constants can depend on the enlargement but are uniform in the admissible laws. For $h\le s\to0$, every weight $0\le b\le1$ evaluated at $(t,X_t)$ obeys
$$
 \frac{1}{s}\int b(t,X_t)|\delta_s V_t|^2\,dt\,dP
 \le C\left(\int b\,dt\,dx\right)^{1/4}.                             \tag{12}
$$
Indeed write $\delta_s V$ as a difference of two residuals and the integral of $B$ over length $s$, with $\ell=(\lambda\sqrt s)^3$ in (4). The weighted squared bound, divided by $s$, is
$C(\lambda^2\|b\|_1^{1/2}+\lambda^{-2})$ for any fixed $\lambda\ge1$ and $s$ sufficiently small. Here $\nu\le s^2/a^2$. Minimize at $\lambda=\|b\|_1^{-1/8}$ for $\|b\|_1\le1$, using (5) otherwise. We only need (12) in the limsup for fixed weights. In fact the bound before minimization is valid for arbitrary measurable path-time weights, replacing the integral of $b$ by its path-time mass. Taking $\lambda$ large and then that mass small proves uniform integrability of $|\delta_s V|^2/s$ along the sequence. Fixed translations of the base time by $O(h)$ preserve this property.

The Eulerian fields are precompact in $L^2$ locally in time. For each fixed spatial smoothing length, their mollifications are uniformly bounded in $L^2_t C^2_x$ with $\partial_t w$ bounded in $L^2_t C^1_x$ by the equations, the pressure estimate and (3). Compactness of the mollified family follows by equicontinuity and spatial compactness. Then use (4) to remove the smoothing. Pass to a subsequence with $u$ converging in measure, allowing the constant sequence of Euler fields. Restrict to the observation window. By compactness on bounded sets we can simultaneously take limits of the first velocity derivatives of the predictors on all compact input sets. Consequently the matrix fields
$$
 A_i^{(h)}(t,x)=\partial_{v_i}F_h(t,x,u(t,x),\ldots,u(t,x)),\qquad 0\le i<m,
$$
converge in measure to a bounded tuple $A(t,x)$. For extra position inputs the diagonal value uses $x$ in every position slot. No compactness of the trajectory laws is required.

## 3. Differencing the forecast

Choose the cutoff $\chi$ of Section 3 of the main proof, with compact support in $O$. Denote the prediction error by $e_t$. Then
$$
 \|\chi(t,X_t)(e_{t+h}-e_t)\|_2=o(\sqrt h).                           \tag{13}
$$
For bounded velocities this follows by the interior margin of the support. In the fourth-moment case the set where $(t,X_t)$ belongs to that support but $(t+h,X_{t+h})\notin O$ has measure $O(h^4)$ by the $L^4$ speed bound and the same margin. On this set estimate the difference itself. Its $L^4$ norm is bounded by a constant times the sum of the $L^4$ velocity norms, $h$ and the $L^4$ norm of the displacements by the uniform Lipschitz bounds. Thus its $L^2$ norm on the exceptional set is $O(h)$. This reasoning does not require a bound on the intercept of $F_h$. The maps can be taken defined on the enlarged window and torus.

Changes in time and position arguments cost $O(h)$ in $L^2$, also for shifted positions. For changes in velocity use the mean-value integral. All the input velocities differ from $V_t$ by quantities tending to zero in measure by (5). Their magnitudes are tight by (3). Along the segment between the two input tuples, the derivative matrices therefore differ from $A_i^{(h)}(t,X_t)$ by bounded quantities tending to zero in measure. By the uniform integrability just proved, their products with the normalized increments tend to zero in $L^2$. Replacing $A^{(h)}$ by $A$ works identically by the uniform spatial marginals. We conclude
$$
 \left\|\chi(t,X_t)\left(\delta_h V_{t+h}
     -\sum_{i=0}^{m-1} A_i(t,X_t)\delta_h V_{t-ih}\right)\right\|_2=o(\sqrt h).        \tag{14}
$$

## 4. Freezing the matrices

For arbitrarily small fixed $\eta>0$ there is a finite smooth partition $\sum_r\psi_r(t,x)^2=1$ and constant real matrix tuples $A^r$ with a common bound independent of $\eta$ such that, for $Y_r(t)=\chi(t,X_t)\psi_r(t,X_t)V_t$ extended by zero,
$$
 \limsup\ h^{-1}\sum_r\left\|
     \delta_h Y_r(t+h)-\sum_{i=0}^{m-1}A_i^r\delta_h Y_r(t-ih)\right\|_2^2\le\eta .  \tag{15}
$$
To see this, approximate $A$ in measure by a smooth bounded matrix field, then pull back a smooth partition of its compact range by small balls and normalize by the square root of the sum of squares. Take their centres as $A^r$. The weighted sum of squared coefficient errors is bounded and arbitrarily small in measure. Equation (14) and uniform integrability give the desired small normalized error. Commuting each fixed smooth cutoff through the shifts adds $O_\eta(h)$ in $L^2$, using $L^4$ control on the velocities and on the material derivative of the cutoff. The partition is fixed before sending $h$ to zero.

Let $\sigma_r$ be the squared time Fourier measure of $Y_r$ as in Section 4 of the main proof. The sum $\sum_r\sigma_r$ obeys (11) with constants $\epsilon,K,d$ independent of the partition for all the finitely many scales used below, once $h$ is sufficiently small. Indeed its squared increment integral equals $\|\delta_s(\chi V)\|_2^2+o_\eta(s)$ by the square partition and the same commutation bound. Use slightly weakened constants in (10). Conversely, at any one fixed $N\ge K$, for any subset $S$ of the partition and the band
$\mathcal B_N=\{\epsilon/N\le |h\xi|\le K/N\}$, one has
$$
 \limsup\frac{\sum_{r\in S}\sigma_r(\mathcal B_N)}{Nh}
 \le C_*\left(\int\chi^2\sum_{r\in S}\psi_r^2\,dt\,dx\right)^{1/4}.     \tag{16}
$$
Use the increment at $s=Nh/K\ge h$, for which $|e^{is\xi}-1|\ge\epsilon/(2K)$ on the band. Commute the cutoffs and apply (12). The constant $C_*$ is independent of $N$, $S$ and the partition.

## 5. Different matrix tuples can lose different bands

Choose $J$ fixed, sufficiently large as specified below, and $J$ pairwise disjoint bands in the variable $z=h\xi$, each of the form $\epsilon/N_j\le |z|\le K/N_j$ with $N_j\ge K$. All lie in $[-1,1]$ away from zero. For a constant bounded tuple $A$ the symbol of (15) is
$$
 (e^{\mathrm i z}-1)\left(e^{\mathrm i z}I-\sum_{p=0}^{m-1} A_p e^{-\mathrm i p z}\right).
$$
After multiplication of the second factor by $e^{(m-1)\mathrm i z}$ its determinant is a monic polynomial of degree $3m$ in $e^{\mathrm i z}$. The exponential is injective on this real interval. Hence at most $3m$ bands can contain singularities for any one tuple. By compactness there is a **common** $\tau>0$ such that for each tuple the minimum singular value of the full symbol is at least $\tau$ everywhere on all but at most $3m$ bands. Otherwise extract a limiting tuple and a fixed set of $3m+1$ bands containing singularities in that limit. Compactness here uses only the predictor derivative bound and the fixed list of bands.

For a band $j$ let $S_j$ collect the exceptional tuples of the partition. Then
$$
 \sum_j \int\chi^2\sum_{r\in S_j}\psi_r^2\le3m\int\chi^2 .
$$
Choose $J$ so large that $C_*(3m\int\chi^2/J)^{1/4}<d/16$. This choice precedes the choice of $\tau$, which precedes the choice of $\eta$ and of the partition. On some band the exceptional mass in (16) is therefore less than $d/16$ in the indicated normalization. By (11) the other tuples on that band contribute at least $d/16$ in the liminf. Plancherel bounds the left side of (15) below by $\tau^2 d N_j/16$. Choosing $\eta<\tau^2 d K/16$ is a contradiction.

The lower bound thus extends to smooth nonlinear short-history predictors under the uniformity assumptions of the theorem. It concerns velocities along actual trajectories, even when the chosen law is nonunique. It gives no lower bound for the error of a turbulence spectrum reconstructed from all initial data.
