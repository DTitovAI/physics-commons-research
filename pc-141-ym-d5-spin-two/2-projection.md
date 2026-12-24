# 2. One direction, four covariances

## The invariant contraction

At separation $R=|x|>0$ set
$$
G(R)=\langle E(x)E(0)\rangle,\qquad
Q(R)=\sum_{ij}\langle S_{ij}(x)S_{ij}(0)\rangle-\tfrac12 G(R)
=\langle B(x):B(0)\rangle-\tfrac38\langle\operatorname{tr}B(x)\operatorname{tr}B(0)\rangle.
$$

Take the separation along Euclidean time first. Wick factors for a mixed time-space component square to $-1$, and for two time indices to $+1$. Thus the Euclidean double contraction becomes the Lorentz double contraction, including its signs. The trace square continues as well. This uses a bilinear covariance with no extra reflection on its first label. Euclidean covariance then permits any separation direction.

At timelike rest, conservation leaves a spatial symmetric two-by-two matrix $A$. The contraction is $|A|^2-|\operatorname{tr}A|^2/2$, the squared norm of its traceless part. Apply this to each vector in a factorization of the positive covariance. Define $d\rho_2(m)$ by summing these squared norms and $d\rho_0(m)$ by summing the squared traces, both relative to
$$
d\lambda_m=\frac{d^2k}{(2\pi)^2\,2\sqrt{|k|^2+m^2}},\qquad m>0.
$$
The variable is mass, and the spin-two weight includes both polarizations.

For a nonzero null momentum $p$, conservation restricts the support to symmetric products in $p^\perp=\operatorname{span}\{p,e\}$ with $e$ a spacelike unit vector. Null rotations act by $e\mapsto e+u p$. They are unipotent. If $C=VV^*$ is the positive shell matrix with $V$ injective, invariance implies $R(u)V=VU(u)$ with $U(u)$ unitary. Indeed the ranges agree and cancellation by a left inverse gives $UU^*=I$. The restriction to this range is also unipotent, hence trivial. The fixed space consists just of $p\otimes p$ by comparing coefficients in $u$. This is the little-group argument also used in [Yu, Section 7](https://github.com/hmyuuu/OP/blob/88fa2acdc0eb0bd8cc0e7354b33ab9b30601149a/problems/PC-141-YM-D5/proof.md#L269-L322). Its trace and Lorentz square both vanish. A vacuum atom would need separate treatment and was excluded.

Integrating $e^{-R\sqrt{|k|^2+m^2}}d\lambda_m$ radially gives $e^{-mR}/(4\pi R)$. Consequently for $Q_2=Q,\ Q_0=G$,
$$
4\pi R Q_j(R)=\int_{(0,\infty)}e^{-mR}\,d\rho_j(m).
$$
These integrals are finite by temperedness and positive energy, since the contracted integrands are bounded by a constant times the trace measure of the tensor. Each $Q_j$ is nonnegative and decreasing in the weak sense. Strict positivity of a smeared $Q$ detects timelike spin two.

## Exact diagonal readout

Write $[F]_{f,h}=\iint f(x)h(y)F(|x-y|)\,dx\,dy$. Use disjoint, individually radial tests with the centers specified in part 1. Put $A(v)=\sigma(fvv^t,hvv^t)$ for unit $v$. By rotations about $n$ this quartic is a quadratic or lower polynomial in $s=(n\cdot v)^2$. Indeed the only monomials are products of the squared axial and transverse lengths of total degree two. Its spherical mean therefore uses moments $(1,1/3,1/5)$. The three axis values have nodes $(0,1/5,4/5)$ with matching weights
$$
(w_1,w_2,w_3)=(1/6,5/9,5/18).
$$
The spherical fourth moment is the sum of the three delta pairings divided by 15. Thus
$$
60\sum_i w_i A(e_i)=4[G]_{f,h}+2[\langle B:B\rangle]_{f,h},\qquad
[Q]_{f,h}=30\sum_i w_i A(e_i)-\tfrac72\sigma(fI,hI).
$$
The angular identity holds after smearing. At finite mesh the same combination is an estimator, with no claim of continuous rotational invariance there. Four covariances refer to four channels at each scale. A statistical measurement can require many samples.

## A finite-mesh control for rotational artifacts

If the bond labels are available, a separate exact check works for any symmetric matrix covariance, even without rotations of spacetime. Average the directions of the three coordinate axes with total weight $2/5$ and those of the four unoriented body diagonals $(1,\pm1,\pm1)/\sqrt3$ with total weight $3/5$, equally within each set. Sign-odd fourth moments vanish, fourth powers average to $(2/5)/3+(3/5)/9=1/5$, and paired squares to $(3/5)/9=1/15$. Therefore the directly contracted finite-mesh combination is
$$
4\sum_i A(e_i)+\tfrac92\sum_{d\ {\rm diagonal}} A(d)-\tfrac72 G_{f,h},
\qquad G_{f,h}=\sigma(fI,hI).
$$
Here $A$ and $\sigma$ may both be taken at the cutoff, and the contraction then refers to the pair of smeared tensor labels there. Subtracting this expression from the four-channel readout measures exactly the error of that angular reduction. In a covariant limit with the chosen test geometry the difference must tend to zero. Its vanishing alone would not establish full covariance or spectral positivity. This fourth-moment identity does not integrate all higher moments. For example the mean of a coordinate sixth power is $7/45$ versus $1/7$.

## From smeared control to a pointwise law

The free expression has the same covariance under rotations about $n$. Its contractions before the factor $b^{-2}$ are $3((\operatorname{tr}K)^2+\operatorname{tr}K^2)$ for $B:B$ and $6\operatorname{tr}K^2$ for the product of traces. This follows by polarizing the symmetric label form. Since $\operatorname{tr}K=0$ and $\operatorname{tr}K^2=6/(16\pi^2 R^6)$, the two comparison kernels are $c_j R^{-6}$ where
$$
c_2=\frac9{32\pi^2 b^2},\qquad c_0=\frac9{16\pi^2 b^2}.
$$
For tests bounded by one, the absolute smeared errors are at most $67e(d)/(2b^2)$ and $e(d)/b^2$, respectively. This also gives a one-scale sufficient test if the lower bound for the spin-two combination is positive.

Fix a nonnegative smooth radial bump bounded by one, supported in the unit ball, of integral $I>0$. Use two translates scaled to radius $\delta R$ with $0<\delta<1/12$, at center distances $R(1\pm2\delta)$ in direction $n$, taking $d$ equal to a third of the center distance. Divide each covariance by $I^2(\delta R)^6$. Every tested distance in the closer pair lies between $R(1-4\delta)$ and $R$, every distance in the farther pair between $R$ and $R(1+4\delta)$. Monotonicity sandwiches $Q_j(R)$ between the normalized averages. With $\epsilon(R)=\sup_{R/4\le d\le R/2}e(d)$,
$$
|R^6 Q_j(R)-c_j|\le C(\delta+\delta^{-6}\epsilon(R)).
$$
Choosing $\delta=(R+\epsilon(R))^{1/7}$ for sufficiently small $R$ gives the limit $c_j$ and, under the rate hypothesis, error $O((\log(1/R))^{-\alpha/7})$. In particular the timelike spin-two weight is nonzero. The argument uses only positivity of the projected shell measure and uniform control of smeared tests.
