# Mixed probes and conditional cascade laws

Notation and assumptions are those of [proof.md](proof.md). This note gives the argument needed from my [PC-4160, issue 1810](https://github.com/OpenRSI-Foundation/physics-commons/issues/1810), adapting its [two-window proof](https://github.com/DTitovAI/physics-commons-research/blob/81a807e6c79fca784985d2a62eed4132505c4ea3/pc-4160-overlap-pressure/windows.md) to products of **different** cluster overlaps and more than one Gibbs draw. The earlier submission is not assumed to have been validated.

## A. Overlaps and common finite tilts

Use independent configuration draws within each Gibbs draw, conditionally independent also across blocks. The joint law is stationary for the original product sampling and for the common-row sampling of [fibres.md](fibres.md). In either case the empirical configuration overlap for shape $X$ of two distinct samples is
$$
 R^X_{N,ij}=|B_N|^{-1}\sum_{x\in B_N}\sigma^i_{x+X}\sigma^j_{x+X}
$$
in growing centred cubes. These converge almost surely by the lattice ergodic theorem. Equivalently first choose the pure labels and then the configurations. The averages of products of the pure-state expectations converge by the same theorem. They are the conditional means of the configuration averages. Their difference tends to zero in $L^2$. Indeed the conditional covariance between two terms is bounded by the sum of the absolute local covariances in the two pure states at the given displacement. The mean of this bound tends to zero at infinity by stationarity, dominated convergence and pure-state tail triviality. In detail the conditional expectation of a fixed local variable given the exterior of a large cube converges in $L^1$ to its mean, controlling covariance against any unit-bounded distant test. Averaging over displacements proves the assertion. Take simultaneous limits for the countably many entries and shapes.

A real function $h$ of finitely many spins implements a finite coupling change by its Walsh expansion, with the constant term irrelevant. Write $\Gamma^h=e^h\Gamma/\Gamma(e^h)$. A shift by that fixed change has equivalent disorder law by the Gaussian components. For any bounded measurable test of the limiting configuration overlaps, its mean under either sampling scheme at fixed disorder is a translation-invariant function of disorder. The common-row disintegration commutes with translations by [fibres.md](fibres.md). Hence the mean is constant almost surely by ergodicity of the independent disorder. Under the common tilt on **all** blocks the same sampling scheme holds at shifted disorder by covariance and row transport. Consequently the annealed limiting array law is unchanged. This also holds for external random finite tilts by Fubini. We never assume invariance of one selected Gibbs law.

## B. Concentration with a product covariance

Fix any nonempty finite list of shapes, repetitions allowed. Let $C_N$ be the product of their empirical overlaps. It is the Gram kernel of tensor products of unit feature vectors on configurations, with diagonal one. Let $C$ be the corresponding limiting off-diagonal product and $\mu_C=\mathbb E C_{12}$ in a single block. Take a standard finite Gaussian probe $H_N$ on those features. We first use just one Gibbs draw. Denote by $A=A(\Gamma)$ the law of the off-diagonal *vector* array of limits given $\Gamma$. It is a translation-invariant function of $\Gamma$ using the empirical definition, with a fixed value for any failed limit. Write $\pi$ for its distribution. Section A also applies to the law of $A$, by using disjoint replica groups for products of tests.

Define
$$
 Z_{N,s}=\Gamma(e^{\sqrt s H_N}),\qquad F_{N,s}=\mathbb E_H\log Z_{N,s},
 \qquad Q_N f(\Gamma)=\mathbb E_H f(A(\Gamma^{H_N})).
$$
For each fixed $s$, $0\le F_{N,s}\le s/2$ by Jensen. In $L^2$ of the original joint law,
$$
 F_{N,s}\to F_s(A),\qquad Q_N f\to(Pf)(A),                 \tag{P1}
$$
where $P$ is an integral-preserving contraction on $L^2(\pi)$.

For the log, approximate $Z$ by the mean of $M$ iid spin-sample weights at fixed field. The averaged mean square error is at most $e^{2s}/M$ and both inverse second moments are bounded by $e^{2s}$ by Jensen. Thus the averaged log error is at most $2e^{2s}/\sqrt M$, uniformly in $\Gamma,N$. For fixed $M$ the Gaussian-averaged log is continuous in the sample covariance matrix, by its positive square root and Gaussian domination. Off-diagonals converge to $C$ and the diagonal stays one. Conditional bounded convergence gives (P1) for the log by sending $M$ to infinity.

For $f(A)=\int a\,dA$ with $a$ a continuous test on $r$ replicas bounded by one, approximate the tilted numerator and denominator by averages over $M$ iid tuples, using weights $\exp(\sum_{j=1}^r H_N(\sigma_j))$. Each squared error has mean at most $e^{2r^2}/M$ and the inverse second moment of the true denominator is at most $e^{2r^2}$. Since the estimated numerator is bounded in modulus by its denominator, the ratio error in mean is at most $2e^{2r^2}/\sqrt M$. The fixed-sample limit works as above with the exact limiting test values retained. Products reduce to disjoint tuples. The resulting algebra is dense by separation of probability laws on a compact countable product and Stone–Weierstrass. Jensen and Section A give the contraction bound and preservation of the mean, proving (P1).

Apply independent probes of variances $1,s$ at windows $N,L$ in that order. The averaged log normalizer splits into $F_{N,1}+\mathbb E_H F_{L,s}(\Gamma^{H_N})$. For fixed $N,H_N$, equivalence under this fixed shift transfers the convergence in probability in (P1), and boundedness transfers it in $L^2$ after averaging. Taking $L$ first, then $N$, gives $F_1+PF_s$. Directly the sample-log argument for the sum of the fields gives $F_{1+s}$, since the sample covariance converges to $1+s$ times the same matrix, including the diagonal, and the error is uniform at this fixed variance.

Thus $F_m/m$ for positive integers is the Cesàro average of $P^jF_1$, $0\le j<m$, and converges in $L^2$ by the mean ergodic theorem. Its limit is constant. Indeed the change of $F_{N,m}$ under each fixed finite tilt $h$ is at most $\sup h-\inf h$. Transfer to the window limit by equivalence, divide by $m$ and let $m$ grow. The limit is invariant under finite coupling changes and translations. Conditioning on a nontrivial threshold would split the extremal law, as the conditional threshold probability at fixed disorder is constant by translation ergodicity. Equivalently one can resample a fixed finite set of bonds independently and transport the Gibbs state. Both endpoints have the original joint law and the log difference is bounded by $2\beta\sum|\Delta J_X|$, finite almost surely. This proves invariance under each finite resampling, as in [Read, IV B](https://arxiv.org/abs/2406.13071).

For fixed variance $s$, errors in bounded spin functions on $r$ replicas going to zero in unperturbed mean absolute value still vanish under the tilt. In one block Jensen on the denominator bounds the averaged density by $e^{2sr^2}$ since the exponent involves a difference of feature sums of norm at most $2r$. The same bound works for $r$ total replicas across several blocks by using each block's own denominator. Gaussian integration by parts gives
$$
 \partial_s F_{N,s}=\tfrac12(1-\mathbb E_H\langle C_N(1,2)\rangle_s)
$$
with brackets for the tilted spins. The derivative is in $[0,1]$. Replace $C_N$ by $C$ at fixed $s$ using the preceding bound and average over the state using Section A. Integrating to one identifies the constant as $c=\mathbb E F_1=(1-\mu_C)/2$.

Put $L_a=m^{-1}\log Z_{N,a^2m}$ for fixed $a>0$. Its conditional Gaussian variance is at most $a^2/m$ by Poincaré and the unit feature bound. Its conditional mean converges to $a^2c$ in the iterated $L^2$ limit, window first, by rounding the variance to an integer using the derivative bound. For $Y=H_N(\sigma)/\sqrt m$ and $0<\delta<1$, exponential Jensen with both signs gives
$$
 \langle |Y-2c|\rangle_m\le\frac{\log2}{m\delta}
 +\delta^{-1}\max_{\pm}(L_{1\pm\delta}-L_1\mp2c\delta).
$$
In the iterated limit the right side has mean tending to $c\delta$. Send $\delta$ down to zero. This estimate for a marked replica remains true when other blocks participate since it uses only its marginal.

## C. Removing all other blocks from the prediction rule

Use finitely many Gibbs draws, iid given the same $S$, each with $r_b\ge1$ replicas. Mark the first replica of block 1, write $r=r_1$, and let $f$ be a bounded measurable test of the limiting array on all these replicas. Tilt every Gibbs draw with the same field, at variance $m$. At fixed spins $f$ uses empirical limits, so is independent of the Gaussian coefficients. Integration by parts against $fY_1$ yields the tilted expectation of $f$ times
$$
 1+\sum_{j=2}^r C_N(1,j)-r C_N(1,r+1)
 +\sum_{b>1}\left(\sum_{j=1}^{r_b} C_N(1,bj)-r_b C_N(1,b\,{\rm new})\right).
$$
An extra replica in each block comes from differentiating its own normalization. At fixed $m$ replace each empirical covariance by the limiting product using the density bound, then remove the common tilt on limiting statistics by Section A. Every term in parentheses cancels **pointwise in the limiting array** by [fibres.md](fibres.md). The left side tends to $(1-\mu_C)\mathbb E f$ by the marked-replica estimate. It follows that
$$
 r\,\mathbb E[f\,C(1,r+1)]=\mu_C\,\mathbb E f+
            \sum_{j=2}^r\mathbb E[f\,C(1,j)].                 \tag{P2}
$$
This includes $r=1$, with the other blocks present. The constant monomial is automatic. All products of finitely many coordinates were available. Polynomial approximation and uniqueness of finite signed measures on the compact countable product give (P2) for any bounded Borel function of the vector overlap. Any replica can be marked by permutation.

For clarity on identification, in one block each shape array and its positive normalized mixtures are exchangeable PSD arrays with diagonal one and the full scalar identities. [Panchenko's ultrametricity theorem](https://arxiv.org/abs/1112.1003) applies. For any $X$ use the two arrays $R^X$ and the normalized sum of the other shapes. They satisfy the joint identities (38) of [Panchenko's multi-species paper, Theorem 4](https://arxiv.org/abs/1310.6679), with weights $a_X,1-a_X$. Thus $R^X$ is a deterministic nondecreasing $1/a_X$-Lipschitz function of the total off-diagonal overlap. This application uses the array hypotheses only. The resulting equalities hold for all shapes simultaneously.

At a threshold $u$ the relation given by total overlap at least $u$ is a partition by ultrametricity. Write $m(u)=\mathbb P(R_{12}<u)$. Given the observed finite array, a new replica joins any block of size $b$ among $r$ at this threshold with probability $(b-m(u))/r$ by (P2). Starting from the root, a finite nested list of thresholds therefore determines the entire extension law: the events of joining existing children are disjoint and their complement inside the parent is the new-child event. These are the Ruelle cascade predictive probabilities, including thresholds with deterministic outcomes. For the Poisson construction calculation see [PC-4160, Section 5](https://github.com/DTitovAI/physics-commons-research/blob/81a807e6c79fca784985d2a62eed4132505c4ea3/pc-4160-overlap-pressure/proof.md). The scalar overlaps are nonnegative. Otherwise a negative threshold with positive lower mass permits arbitrarily many singleton blocks with positive probability, violating Gram positivity. This reasoning works for each shape too. Finer meshes determine the finite-dimensional laws.

Critically, the same predictions hold conditional on every other block and the full cross matrix: one replica already present in each block reveals every cross entry. Start with one in each, use (P2) at $r=1$, then add replicas in any order. The within-block arrays are independent copies of the same synchronized cascade, independent of the cross matrix under the averaged experiment. This proof uses the conditional prediction of the whole extension, not just independence of pair marginals.

## D. Diagonal and synchronization audit

Here are details ensuring that the hypotheses in Section C concern the right diagonal. For any of the scalar overlaps used there the finite configuration matrices are PSD with diagonal one, also for normalized infinite sums by summability. Their limiting exchangeable Gram array thus admits the Dovbysh–Sudakov representation with an optional diagonal correction (see [Read, VI C](https://arxiv.org/abs/2406.13071)). Apply it to off-diagonal entries and call the iid vectors conditional on the directing measure $v_i$. Let $q_*$ be the supremum of the support of the scalar pair law. By (P2), for $x<q_*$ the conditional probability that the next entry in the first row exceeds $x$ is at least $\mathbb P(R_{12}>x)/r$. The product bound for avoidance tends to zero. Hence $\sup_{j>1}R_{1j}=q_*$ almost surely. By separability the first vector belongs to the support and almost surely there are later draws arbitrarily close to it. Thus $\|v_1\|^2\le q_*$ and $q_*\ge0$. Apply to all rows and use $q_*\le\|v_1\|\sqrt{q_*}$ to obtain $\|v_1\|^2=q_*$, also at zero. The true Hilbert diagonal is consequently deterministic, so the tests of the full Gram matrix in Panchenko's theorem are allowed. This argument does not replace the configuration diagonal in the Gaussian calculation.

One can check synchronization without assumptions on a particular finite species model. For $x=R^X$, $y$ the normalized sum of the other shapes, all three scalar arrays $x,y,a_X x+(1-a_X)y$ are ultrametric by the previous argument. If the support of the pair law of $(x,y)$ contained two strictly crossed points, take small separated neighbourhoods of them. There is positive probability for edges $12,13$ to lie one in each, by (P2) at $r=2$. In each coordinate the edge $23$ must then equal the smaller value by ultrametricity. Its positive weighted sum is strictly below both other sums, impossible. Thus the support is coordinatewise ordered and the weighted sum determines $x$ by a nondecreasing $1/a_X$-Lipschitz function on its support. This also proves $l=\sum_X a_X l_X$ by taking totals approaching their lower edge and using summability.
