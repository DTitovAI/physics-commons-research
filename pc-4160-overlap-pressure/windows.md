# Independent check of the two limiting operations

This note gives a second proof of (3) in [the main argument](proof.md), and a way to check that the velocity is deterministic without selecting versions simultaneously for all finite coupling changes.

## Two windows taken in succession

Fix $p$ and $t\ge0$. Independently probe windows $N$ and $L$ with $H_N$ and $\widetilde H_L$, both constructed as in Section 2. Put
$$
 B_{N,L}=\mathbb E_{H,\widetilde H}\log\Gamma\exp(H_N+\sqrt t\,\widetilde H_L).
$$
This is bounded between zero and $(1+t)/2$ regardless of the windows. The covariance matrix on a fixed number of iid sampled configurations has diagonal $1+t$ and off-diagonals $C_N+t C_L$. For almost every initial $\Gamma$, on every fixed sample size these matrices converge almost surely to the matrix with diagonal $1+t$ and off-diagonals $(1+t)D^p$ as $\min(N,L)\to\infty$. The same is true for the iterated limit in the order $L$ first and $N$ second. The Gaussian average of the sample log is continuous even at a singular matrix. Its difference after spin averaging from the true pressure is at most $2 e^{2(1+t)}/\sqrt M$ for sample size $M$, independently of both windows. This proves convergence to $F_{1+t}(A)$ in the iterated limit in $L^2$ whenever the inner limit exists.

Now use the identity
$$
 B_{N,L}=F_{N,1}(\Gamma)+\mathbb E_H F_{L,t}(\Gamma^{H_N}).
$$
For fixed $N$ and a fixed realization of the **first** Gaussian polynomial the joint state law after the finite coupling change is absolutely continuous with respect to the original one. The $L^2$ convergence of $F_{L,t}$ gives convergence in probability after this change, and all pressures are bounded. Hence for fixed $N$ the inner limit in $L^2$ exists by bounded convergence over the first field and is $F_{N,1}+Q_N F_t$. Sending $N$ to infinity yields $F_{1+t}=F_1+P F_t$. This proof has no estimate growing with the number of sampled spins beyond the fixed-variance empirical log error. In particular it does not need to transfer an $L^2$ error through a sequence of disorder laws.

## A resampling test of the invariant limit

Under the original $\mathbb P$, resample any fixed finite set of coupling coordinates from its product law independently and apply the finite Gibbs change of measure from old to new couplings. The output has joint law $\mathbb P$ by covariance. At the two endpoints the finite-window pressures for integer variance $m$ differ by at most $2\beta\sum|\Delta J_X|$. The random sum is finite almost surely and independent of $m$ in this coupling. For fixed $m$, take the window limit in probability at both endpoints, then divide by $m$ and let $m$ grow. Thus the two velocities coincide almost surely. This is invariance modulo null sets under each finite resampling operator, of which only countably many are needed. Translation invariance also holds. The zero-one characterization in [Read, Sec. IV B](https://arxiv.org/abs/2406.13071) gives constancy for the joint extremal law. Equivalently, conditioning on a threshold event of intermediate probability preserves all the resampling identities and translations, contradicting extremality.

## Which limits are essential

For fixed replica count the factor $e^{2sM^2}$ in (2) is harmless when the window goes to infinity first. Keeping a fixed finite support while sending $s$ to infinity would instead give zero pressure per unit variance for a finite-state Gaussian vector. For example, take $n$ equally weighted coordinates with diagonal covariance one and off-diagonal $c$ in $(0,1)$. With $s$ fixed and $n\to\infty$ the expected log normalizer divided by $s$ tends to $(1-c)/2$ by the same sample bound applied to the independent part. For fixed $n$ its numerator is at most $\sqrt{2(1-c)s\log n}$ by a Gaussian maximum bound. This example tests the order of limits only. It is not a spin-glass metastate.
