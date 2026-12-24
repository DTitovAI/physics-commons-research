# 3. Recovering the endpoint by integrated action insertions

The idea of relating energy changes to the excess action has a long history, including [C. Michael, section 2](https://arxiv.org/pdf/hep-lat/9504016) and [H. B. Meyer, section 2](https://arxiv.org/pdf/hep-lat/0609007). Here we integrate on finite periodic volumes before taking the limits. We use reflected local measurements, with both the original probes and their first time differences. No differentiability of an infinite-volume gap or extraction of a single eigenvector is required.

## 3.1. Choose the probe family once at the target coupling

Fix large $b$, $R$ the largest dyadic integer at most $\sqrt b$. Use three real slice probes with weight $1/4$ each.

1. The normalized real trace $P$ of a fixed unit spatial plaquette.
2. The two even functions $f_1,f_2$ from [section 1](1-trials.md), with smoothing and geometry fixed at $b,R$.

In addition use a sequence $u_i$ of real gauge-invariant continuous future cylinders of supremum norm at most one with weights $2^{-i}/4$, $i\ge1$. Use a sequence with dense complex span in the site Hilbert space. For example take real rational polynomials in real and imaginary link entries on all finite future supports, project by local gauge averaging and normalize each by the larger of one and a uniform polynomial bound. Polynomial approximation, contraction of the averaging and the site norm bound by the ordinary norm prove density. Include the first $J$ of these in a finite test.

Write $v_f=[f-\mu f]$ in the target state. The measure in the theorem is the sum $\nu=\sum_f w_f\nu_{v_f}$ of transfer spectral measures, with total mass at most one. This is a positive mixture of squared norms. Cancellations between different probes are excluded. A spectral projection on $\Omega^\perp$ kills all $v_f$ only if it is zero. Thus the right endpoint of the support is exactly $\|T|_{\Omega^\perp}\|$, including one if another stationary vector exists.

## 3.2. A plaquette keeps the finite-volume measurements positive

Take any sufficiently large even periodic side $L$ and coupling $s\ge0$. Write $\mu_s$ for its Wilson expectation, $C(t)$ for the centered time correlation of $P$ there. Uniformly in $L,s$,
$$
 C(0)-C(1)\ge c(1+s)^{-2},\qquad C(0)\le C(1+s)^{-2}. \tag{9}
$$

For the upper bound use the translated Gaussian calculation of [6489, section 1](https://github.com/DTitovAI/physics-commons-research/blob/fd768724ae33cbd73f343e6f6b1acc8ca239a9d7/pc-141-ym-c6-plaquette-window/1-reflection.md) at one link, in real and imaginary matrix entries for both groups. For $s>0$ the deleted crossing form of section 1 applies already on the even torus. The unit Gaussian functions $\phi_x(z)=(2s/\pi)^{D/4}\exp(-s|z-x|^2)$, $D=2N^2$, satisfy
$$
 e^{sx\cdot y+u\cdot(x-y)}
 =e^{sN+|u|^2/(2s)}\langle\phi_x,\phi_{y+u/s}\rangle
$$
since $|x|^2=|y|^2=N$. Apply Cauchy–Schwarz in the deleted form tensored with Gaussian feature space. In either diagonal term the two translations cancel, leaving the original crossing after restoring $e^{sN}$. Thus $\mathbb E e^{u\cdot(X-Y)}\le e^{|u|^2/(2s)}$. Integration of the coordinate tail bounds gives $\mathbb E\|I-U_p\|^4\le C/s^2$ by temporal gauge, choosing a direction of the plaquette as time. Use $1-P=\|I-U_p\|^2/(2N)$ and boundedness for $s\le1$.

For the lower bound condition off one link of the plaquette, writing its word $U$ starting with this link in positive orientation. For any $U\in SU(N)$ some unit traceless Hermitian $B$ has a nonzero first or second derivative of $\operatorname{ReTr}(e^{itB}U)/N$ at zero. Indeed if all first derivatives vanish the Hermitian imaginary part is scalar. If all second derivatives vanish then $\operatorname{Tr}(B^2\operatorname{Re}U)=0$ for every such $B$, where $\operatorname{Re}U$ denotes Hermitian real part. For $N=3$ diagonalize the real part and use permutations of $\operatorname{diag}(1,-1,0)$ to force it to be zero. For $N=2$ the real part is already scalar by the eigenvalue pair, so it too must vanish. The remaining possibilities $\pm iI$ have determinant different from one in these groups. Compactness gives a finite list of directions and a uniform positive lower bound on the maximum of the two derivative magnitudes for some list member.

Choose a sign with nonnegative first derivative of the conditional log density. Its second derivative has magnitude at most $Cs$ since only six faces use the link. For $h=\epsilon/\sqrt{1+s}$, both rotations by $h,2h$ with that sign have new density at least $e^{-C\epsilon^2}$ times the initial density. One displacement of $P$ is at least $c h^2$ for sufficiently small fixed $\epsilon$. Indeed the two displacements recover $hP'(0)$ and $h^2 P''(0)$ by an invertible two by two Taylor system up to $O(h^3)$. Partition the link values by a successful direction, sign and step. Comparing the two endpoints with any common constant and changing variables by each fixed rotation gives conditional variance at least $c h^4$. The time-one plaquette is exterior to this link, hence
$$
             2(C(0)-C(1))=\mathbb E|P(0)-P(1)|^2\ge c h^4 .
$$

## 3.3. The finite-volume identity

Let $\tau$ be unit forward time shift and put
$$
 p_{f,j}=(1-\tau)^j((1+\tau)/2)^n f,\quad
 M_j(s)=\sum_f w_f\{\mu_s((\theta p_{f,j})p_{f,j})-(\mu_s p_{f,j})^2\},\qquad j=0,1.
$$
Use the finite family, an even $L$ with the entire shifted support strictly before the far reflection plane and spatial supports embedded without wraparound, and $2n+2<L$. Reflection here is about the site plane at zero. All summands are nonnegative by site positivity applied to the centered functions. In fact
$$
                         M_j(s)\ge c\,4^{-n}(1+s)^{-2} . \tag{10}
$$

To see this, for the fixed plaquette alone use the periodic transfer $K$ in the spatial gauge-invariant space, with eigenvalues $\kappa_i\ge0$ and eigenvectors $e_i$. Its continuous bounded kernel makes it Hilbert–Schmidt. With $A$ multiplication by the centered plaquette,
$$
 C(t)=\frac{\operatorname{Tr}(K^{L-t}AK^tA)}{\operatorname{Tr}(K^L)}
     =\frac{\sum_{\kappa_i>0,j}\kappa_i^L|\langle e_i,Ae_j\rangle|^2
       (\kappa_j/\kappa_i)^t}{\operatorname{Tr}(K^L)},\quad 0\le t<L .
$$
Use $x^0=1$ also at zero. Thus these finitely many moments have positive representing weights $d\rho(x)$ on $x\ge0$, allowing $x>1$. For the reflected plaquette polynomials the sum of lags appears, giving the integral of $(1-x)^{2j}((1+x)/2)^{2n}$. The second factor is at least $4^{-n}$. For $j=0$ use $C(0)\ge C(0)-C(1)$, and for $j=1$ use
$$
 \int(1-x)^2\,d\rho\ge (C(0)-C(1))^2/C(0).
$$
Equation (9) proves (10) with the fixed weight.

Define an action insertion by
$$
 B_j(s)=\sum_f w_f\sum_{p\ {\rm face}}
 \operatorname{Cov}_{\mu_s}\big((\theta p_{f,j}-\mu_s p_{f,j})
 (p_{f,j}-\mu_s p_{f,j}),\operatorname{ReTr}U_p\big).
$$
The probes are frozen as $s$ varies. Direct differentiation of the compact integral gives $M'_j=B_j$, including the derivative of the centering term by reflection symmetry. At $s=0$ independent Haar links give $M_0(0)=M_1(0)>0$. A reflected future cylinder at strictly negative times is independent of the opposing future, and vice versa. Only the product of the two time-zero shift coefficients survives centering. Those coefficients are $2^{-n}$ for either polynomial. Therefore
$$
 \tfrac12\log\frac{M_0(b)}{M_1(b)}
   =\tfrac12\int_0^b\left(\frac{B_0(s)}{M_0(s)}-\frac{B_1(s)}{M_1(s)}\right)ds . \tag{11}
$$

## 3.4. Order of limits

At fixed $n,J$ take the above **integrals as numbers** along the sequence of even volumes defining the vacuum at $b$. The left side converges by locality and (10). No limit for the integrand at other couplings is required. Then send $J$ to infinity using summability and boundedness. In the site space the two limiting sums are $\int(1-\lambda)^{2j}((1+\lambda)/2)^{2n}d\nu$, so (11) gives $X_n$. Finally take $n\to\infty$.

Indeed normalized tilting by $((1+\lambda)/2)^{2n}$ decreases the mean of the decreasing function $(1-\lambda)^2$, by the nonpositive covariance with the increasing next tilt. The mass below any fixed distance from the top of the support becomes exponentially negligible by comparison with a smaller neighborhood of the top. It follows that $D_n\downarrow1-e^{-m}$. This works for a continuous edge and for $m=0$. A phase with several stationary vectors gives zero by design. We have not identified the gap above the whole stationary space in that case.

[4. Resolution bounds and the outstanding sum](4-scaling.md)
