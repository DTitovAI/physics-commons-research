# An excluded Schmidt interval for eight-setting Bell tests at 66% efficiency

Let a pure two-qubit state have squared Schmidt coefficients $(1+v)/2,(1-v)/2$, with $0\le v\le1$. Each party may use up to eight arbitrary binary qubit POVMs, followed by independent symmetric erasures. We construct a local model of the complete three-by-three outcome table at $\eta=33/50$ whenever $0\le v\le v_8$, where
$$
(1+v_8)\left(\frac{\operatorname{atanh}v_8}{v_8}-\frac18\right)=\frac{34}{33},
\qquad 0.16517656098<v_8<0.16517656100.
$$
Thus a search for a violation among pure states must use a larger squared Schmidt coefficient above $(1+v_8)/2\simeq0.58258828049$. This includes every orientation of all settings and unbinned no-click outcomes. It also applies to convex mixtures of the covered pure states and separable states. Whether the target has any violation is open.

## Constructing one lossy detector and one perfect detector

Take the Schmidt basis and positive Schmidt amplitudes. Write $z=\lambda_3$, $c=\sqrt{1-v^2}$, $T=\mathrm{diag}(c,-c,1)$ and use probability area measure $d\sigma$ on the unit sphere. On Bob's side the response to a projective setting $y$ is the sign of $y\cdot\lambda$. For a pure conditional Bloch vector $r$ the sphere density $f_r(\lambda)=4(r\cdot\lambda)_+$ reproduces its quantum probabilities. Indeed the mass is one, and $\int\operatorname{sgn}(y\cdot\lambda)\lambda\,d\sigma=y/2$. The even part of $f_r$ integrates to zero against the sign. Values on equators can be fixed arbitrarily.

For Alice's projective setting $x$ and outcome $j=\pm1$, let $p_j$ be its ideal probability and $r_j$ the conditional Bloch vector on Bob. In the Schmidt basis
$$p_j=(1+jvx_3)/2,\qquad p_j r_j=(v e_3+jTx)/2.$$
Branches of probability zero contribute zero. Consequently
$$
\sum_jp_j f_{r_j}(\lambda)=2\big(vz+\max(|vz|,|Tx\cdot\lambda|)\big).
$$
For the list of axes $X$ put $H_X(\lambda)=\max(|vz|,\max_{x\in X}|Tx\cdot\lambda|)$ and $M_X=2\int H_X\,d\sigma$. Given a desired one-sided efficiency $a\in[0,1]$, let
$$
F_0(\lambda)=2a H_X(\lambda)+2(1-a)v|z|+2vz.
$$
It dominates $2a(vz+H_X)$ since $|z|+z\ge0$. Its mass is $aM_X+(1-a)v$. Whenever this is at most one, add the missing mass as a constant density to form a probability density $F$. Bob's marginal is exact for every setting because its odd part is $2vz$. Alice locally emits $j$ with probability $a p_j f_{r_j}(\lambda)/F(\lambda)$ and otherwise emits a miss. Set any valid rule where $F=0$. The joint-click probabilities are exactly $a P(j,b|x,y)$, and the unmatched Bob probabilities are $(1-a)P_B(b|y)$. The seed distribution depends on the list of available settings and the state, independently of the settings actually chosen.

## A cap estimate for every list of axes

Let $m\ge2$ be an upper bound on the number of axes and assume $v\le1-1/m$. We show
$$
 M_X\le 1+(1-v^2)\left(\frac{\operatorname{atanh}v}{v}-\frac{1}{m}\right).
$$
The quotient is defined by continuity at zero. Set $B(\lambda)=|T\lambda|=\sqrt{1-v^2+v^2z^2}$ and $u=T\lambda/B(\lambda)$. Then $H_X/B=\max(v|u_3|,\max_x|u\cdot x|)$. Integration after the change of directions multiplies $d\sigma(u)$ by $|\det T|^{-1}|T^{-1}u|^{-3}$. This follows by taking the volumes of radial cones under the linear map, or by integrating a radial Gaussian in polar coordinates. Including the additional $B=1/|T^{-1}u|$ factor gives a weight at least $c^2$ since $|\det T|=c^2$ and $|T^{-1}u|\le c^{-1}$.

For uniform $u$, each $|u\cdot x|$ is uniform on $[0,1]$. For $0\le t\le1/m$, the chance that all these absolute projections are at most $1-t$ is at least $1-mt$ by the union bound. Also $v|u_3|\le1-t$ on this range. Integrating the lower bound from zero to $1/m$ gives a mean support deficit of at least $1/(2m)$. Hence
$$2\int (B-H_X)\,d\sigma\ge (1-v^2)/m.$$
Finally $2\int B\,d\sigma=2\int_0^1\sqrt{1-v^2+v^2 z^2}\,dz=1+(1-v^2)\operatorname{atanh}(v)/v$, as claimed. For an actual finite list one can use the exact $M_X$ from its support function in place of this universal bound.

## The complete symmetric erasure table

If both parties have at most $m$ axes, the bound holds with roles exchanged. Use either one-sided model with equal probability for a fraction $t=4a/(1+a)^2$ of trials, and output two misses on the remaining trials. Each detector clicks with probability $t(1+a)/2=\eta=2a/(1+a)$. Joint clicks carry the ideal two-party law with factor $ta=\eta^2$, each single click carries its ideal marginal with factor $t(1-a)/2=\eta(1-\eta)$, and the double miss has probability $(1-\eta)^2$. These are identities for each pair of settings and each outcome.

At $\eta=33/50$, take $a=33/67$. Substitution into $aM_X+(1-a)v\le1$ reduces the sufficient test to $(1+v)(\operatorname{atanh}(v)/v-1/m)\le34/33$. The left side is strictly increasing for $m=8$ by its power series with positive coefficients. The stated rational bracket follows by positive-series evaluation with a geometric tail. Each binary qubit POVM is an eigenbasis measurement followed by a local stochastic relabeling using its effect eigenvalues. Apply that relabeling on clicks only to handle the entire POVM class. Convexity yields the mixed-state statement.

For the maximally entangled pair $v=0$, the same calculation gives $M_X\le 2-1/m$. Thus $a=m/(2m-1)$ is allowed, or symmetric efficiency $\eta=2m/(3m-1)$. At $m=8$ the certified local range extends to $16/23\approx69.5652\%$. Any smaller efficiency follows by additional independent thinning. This is a sufficient threshold.

## A density-matrix test for mixtures

Write $\rho=W W^\dagger$ using four columns, allowing zero columns. Set $J=\sigma_y\otimes\sigma_y$ and $c_a=\|W^T J W\|_1$ (sum of singular values). The number $c_a$ is independent of the factorization, since two square factors of the same positive matrix are related by a right unitary. A sufficient condition for the same local model by convex mixing is
$$c_a\ge\sqrt{1-v_8^2}.$$
This quantity is the two-qubit concurrence of assistance. The following equal-concurrence decomposition explains how it enters the loss problem. [Laustsen, Verstraete and van Enk](https://arxiv.org/abs/quant-ph/0206192).

By unitary congruence (Takagi factorization), choose the columns so that $W^TJW=\operatorname{diag}(s_i)$, $s_i\ge0$. The real symmetric matrix $A=\operatorname{diag}(s_i)-c_a\operatorname{Re}(W^\dagger W)$ has trace zero. Choose a real orthogonal $O$ diagonalizing $A$ and put $W'=WOH$, where $H$ is any normalized real four-by-four Hadamard matrix. Every diagonal entry of $H^T O^T A O H$ is $\operatorname{Tr}A/4=0$. The new columns $y_j$ consequently satisfy $y_j^T J y_j=c_a\|y_j\|^2$. Their outer products still sum to $\rho$. For a normalized pure two-qubit state with coefficient matrix $K$, its concurrence is $|y^T J y|=2|\det K|=\sqrt{1-v^2}$, by the Schmidt singular values. Every nonzero column therefore gives the same $v=\sqrt{1-c_a^2}$. Under the stated bound all components are covered by the pure-state result. This test is sufficient and coexists with the usual local model for all separable states.

## Two-setting calibration

Independently instantiate the published Eberhard family with $|\psi\rangle=(|00\rangle+q|11\rangle)/\sqrt{1+q^2}$, $q=10^{-6}$. Each party uses first plus-projector $|1\rangle\langle1|$. The second plus rays are proportional to $\sqrt q\,|0\rangle+|1\rangle$ for Alice and $\sqrt q\,|0\rangle-|1\rangle$ for Bob. The Clauser–Horne functional sums joint plus probabilities with signs $(+,+,+,-)$ and subtracts the two first-setting plus marginals. A miss is included as a non-plus event. Its local bound is zero. At efficiency $\eta$ its value is
$$
\frac{q^2}{1+q^2}\left[\eta^2\left(1+\frac2{1+q}\right)-2\eta\right].
$$
Its critical efficiency is $2000002/3000001$, within $10^{-6}$ above $2/3$. The released checker returned L2, zero points, and a negative gap at $33/50$ for this control. The exclusion theorem concerns a different set of states and is verified by its proof. [OpenPhysics-Bench official package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-eberhard-qubit).

## Context

Eberhard's construction approaches $2/3$ from above. Gisin and Gisin gave the singlet detection model. Renner and Quintino describe positive-part steering densities and rejection envelopes for communication protocols. We use their sphere representation and derive the finite-setting cap deficit and a proposal density fitting the single-click statistics of an independently erased state. The published problem records restrictions by setting count or by binned Bell facets. Our exclusion is instead uniform in all up-to-eight choices on both sides for a specified interval of Schmidt spectra. The separate singlet problems PC-852 and our earlier work on an asymmetric detector are different efficiency questions. No improved violation or absolute critical efficiency is claimed. [Eberhard](https://doi.org/10.1103/PhysRevA.47.R747) · [Gisin and Gisin](https://arxiv.org/abs/quant-ph/9905018) · [Renner and Quintino](https://arxiv.org/abs/2207.12457) · [Problem 82](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit) · [PC-852](https://github.com/OpenRSI-Foundation/physics-commons/issues/235).

For comparison only, the subsequent PC-852 statement reports Pirinen's all-directions equal-efficiency lower bound $10000/14057\approx0.711389$ for the singlet alone. It is stronger at $v=0$ than the $16/23$ cross-check derived here. The contribution submitted here concerns the interval of **nonmaximally** entangled states and the mixed-state test. The finite-axis proof and the calibration use only pre-cutoff mathematical inputs. The previously submitted six-axis singlet result uses one perfect detector. [PC-852 statement, including the independent bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/235) · [six-axis result](https://github.com/OpenRSI-Foundation/physics-commons/issues/305).
