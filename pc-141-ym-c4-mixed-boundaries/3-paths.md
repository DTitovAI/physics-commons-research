# 3. Estimates on a finite cylinder

The rest of the proof is independent of test (2). Use a circle of $L$ edges along $x$, an interval $0\le y\le L$ and a periodic time direction of period $M$. Assume $6\le L\le\sqrt b$, $b$ large, and $M\ge20(\lceil\sqrt b\rceil+2L+1)$. Constants depend only on $N$. Use the unnormalized Frobenius norm on matrices. We need bounds with constants independent of this cylinder, including its two free faces. The construction adapts the path comparison in [C5](https://github.com/DTitovAI/physics-commons-research/blob/06e7961f77ff800e8ca07344651bb21c4c90e5ca/pc-141-ym-c5-coarse-band/2-rectangles.md) and the Gaussian comparison in [C12](https://github.com/DTitovAI/physics-commons-research/blob/cab7bcdb8c85c704eeadf6a2689cb2afc1875bc6/pc-141-ym-c12-transfer-intervals/1-trials.md). We give arguments here for the three-dimensional mixed geometry.

## A lag in a periodic direction

Use either periodic direction for transfer, and denote its period by $D$. Set its links to identity between slices $0$ and $h$, with the seam outside, $0\le h<D$. Let $G$ be a spatial matrix product along a path, or an average of products between the same endpoints. The endpoint comparison uses this gauge, including for open paths. The real inner product of the two copies at lag $h$, averaged in the measure, is a sum of terms
$$
 \frac{\lambda_i^{D-h}\lambda_j^h}{Z_P(D)}
     |\langle j,G_{\alpha\beta} i\rangle|^2
$$
over physical modes $i$, **raw** modes $j$, and matrix entries. Here $\lambda_i,\lambda_j$ are eigenvalues of $T$, and $G_{\alpha\beta}$ acts by multiplication. This is the transfer trace with the projection on the complementary arc. Use $T^0=I$. Each term is convex in the integer lag because the eigenvalues are nonnegative, including the possible zero at one endpoint by the discrete convexity inequality. The expected one-slice squared norms are the same at both ends, by translation and gauge invariance of the norm. Consequently
$$
 \mathbb E\|G(X_0)-G(X_h)\|^2
 \le h\,\mathbb E\|G(X_0)-G(X_1)\|^2. \tag{10}
$$
For matrix products the left hand side is a loop comparison with its longitudinal transports restored. This proof uses neither a free-axis rotation to a periodic model nor an open Wilson line acting in the vacuum sector alone.

## One step by a common Gaussian perturbation

Retain the transfer notation of [part 1](1-test.md). In the joint density of two adjacent layers with the connecting links fixed to identity, remove the factor $\exp(b X\cdot Y)$, where the real dot product uses all real and imaginary entries. What remains, up to normalization, is the kernel
$$
 a(X)\,(T^{D-1}\Pi)(Y,X)\,a(Y).
$$
This is real, symmetric and positive semidefinite since $T$ and $\Pi$ commute. Thus integrating the inner product of identical feature maps at $X,Y$ against it gives a nonnegative number.

Let $z$ be a standard real Gaussian on the entry coordinates and $\psi_X(z)=\exp(\sqrt b X\cdot z-b|X|^2/2)$. Extend path products to arbitrary complex matrices, using adjoint on reversal. Assume each path uses every unoriented edge at most once. For independent standard real entry noises $\xi$,
$\mathbb E_\xi G(X+\xi/\sqrt b)=G(X)$ by multilinearity on each path. Apply the positive kernel to the features
$$
 \psi_X(z)\big[G(z/\sqrt b-X)-G(X)\big]
$$
with the real matrix inner product in Gaussian $L^2$. The product $\psi_X\psi_Y$ restores the removed exponential and shifts the Gaussian mean to $\sqrt b(X+Y)$. In the shifted inner product the deterministic parts are $G(Y)-G(X)$ and its negative. The remaining two centered parts are the noise fluctuations at $Y$ and $X$ with the same noise. Cauchy's inequality and equality of the corresponding marginals give
$$
 \mathbb E\|G(X_0)-G(X_1)\|^2
 \le\mathbb E\mathbb E_\xi\|G(X_0+\xi/\sqrt b)-G(X_0)\|^2. \tag{11}
$$

For one path with $k$ perturbed distinct edges interspersed with fixed unitaries, the inner variance is $N[(1+2N/b)^k-1]$. Indeed the mean is the original unitary and integrating a noisy factor against its adjoint gives $(1+2N/b)I$ in either orientation. For two paths, average over unshared noises first. Only the $k$ shared edges remain noisy in each path, even for opposite orientations. The absolute covariance is bounded by the same variance by Cauchy's inequality. For path lengths at most $10\sqrt b$ this is at most $C k/b$. For an average with nonnegative weights summing to one let $p_e$ be the probability of using edge $e$. Counting shared edges of two independent paths proves
$$
 \mathbb E\|G(X_0)-G(X_1)\|^2\le\frac Cb\sum_e p_e^2 . \tag{12}
$$
For normalized or unnormalized traces the analogous bound follows from the same proof and $|\operatorname{Tr}H|^2\le N\|H\|^2$. Averages of scalar loop traces at different base points are allowed.

## Rectangles and alignment

For a straight segment of length $m$ in $y$, equations (10) and (12) bound the expected squared distance of the rectangle holonomy from identity by $Cmh/b$ for a lag $h$ in either periodic direction. The same proof with a single edge gives $C/b$ on every elementary face, since each face has a periodic direction. These statements hold at any allowed base and with reversed orientations.

For a rectangle winding once in $x$, split the longitudinal traversal into two lengths less than $L$. The full holonomy is the product of the two rectangle holonomies up to transport of base points and order, by cancelling the common segment. Unitary invariance and the squared triangle inequality now give $C L m/b$ also for the full period. In particular, transport the positive $x$ loop based at $(x,y)$ at time zero back to $(0,0)$ by the prefix of the bottom row to $x$ followed by the $y$ segment. Call it $\widetilde H_{x,y}$ and write $H$ for the bottom loop based at $(0,0)$. The transported bottom loop based at $x$ equals $H$ exactly by cyclic shift with conjugation. Thus
$$
 \mathbb E\|\widetilde H_{x,y}-H\|^2\le C L y/b . \tag{13}
$$

## A better estimate in the transverse plane

Let $R$ be the least power of two at least $L$. In a $y$ by time rectangle of sides $1\le m,h\le u\le R$, with $m\le L$, replace the straight $y$ segment by the mean of $r=\lfloor\sqrt u\rfloor$ detours. A detour moves forward by $i$ in $x$, travels $m$ in $y$, then back by $i$ in $x$, for $0\le i<r$. Since $r<L$ these are paths with distinct edges. The two sets of end segments contribute at most $2r$ to the squared usage sum, and the middle segments contribute $m/r$. The mean differs from the original line in expected squared norm by at most $Cmr/b$ by Jensen and the rectangle estimate in the $x$ transfer direction. Apply this at both times, and use (10) and (12) for the mean in the time direction. The result is
$$
 \mathbb E\|I-U_{m\times h}\|^2
 \le C [mr+h(2r+m/r)]/b\le C u^{3/2}/b . \tag{14}
$$
Zero sides give zero. We will use this estimate in a region in temporal gauge. Extending the $y$ interval to $R$ by identity edges in that gauge merely clips every such rectangle at the upper free boundary. The bound is unchanged. The exponent $3/4$ in root mean square is strictly below one, which will make the interpolation sum converge.
