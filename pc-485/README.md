# A finite-lag test of independent switching defects in resistance noise

Denis Titov (DTitovAI), independent researcher. Partial result for [Physics Commons PC-485](https://openrsi-foundation.github.io/openrsi-physics/#commons/p/PC-485), which uses expert review.

Two conductors can have identical resistance spectra, including an extended inverse-frequency band, and still differ in whether independent two-state defects can account for their noise. This note gives a test using third and fourth joint cumulants of a single measured resistance trace. A difference of fourth cumulants isolates a **positive** relaxation-rate measure even for asymmetric switching and an arbitrary independent stationary Gaussian background. It gives a finite-lag reconstruction and an exact criterion for compatibility through fourth order. All identifiability statements below concern population statistics. Neither a microscopic chemical species nor the mechanism in a particular film is identified by the theorem alone.

## What to measure

Write $X$ for the centered stationary resistance signal. In the model $X=G+\sum_i X_i$, $G$ is centered stationary Gaussian of arbitrary covariance and the $X_i$ are independent stationary, continuous-time, two-state Markov processes, independent also of $G$. Assume finitely many fluctuators, with positive switching rates. For fluctuator $i$, put $\lambda_i=k_{i,+}+k_{i,-}$, $v_i=\operatorname{Var}X_i>0$, and $b_i=x_{i,+}+x_{i,-}$ for its two centered levels. At each distinct relaxation rate define

$$S_\lambda=\sum_{\lambda_i=\lambda}v_i^2,\qquad B_\lambda=\sum_{\lambda_i=\lambda}v_i b_i,\qquad C_\lambda=\sum_{\lambda_i=\lambda}v_i b_i^2.$$

For fixed central delay $g>0$ and total lag $T\ge g$, form

$$H_g(T)=\tfrac12\{\operatorname{cum}(X_0,X_0,X_g,X_T)-\operatorname{cum}(X_0,X_0,X_0,X_T)\}.$$

Then

$$H_g(T)=\sum_\lambda S_\lambda(1-e^{-\lambda g})e^{-\lambda T}.$$

In particular it is nonnegative, completely monotone in $T$, and uses at most three distinct instants per cumulant. Its positive weights cannot cancel at a repeated rate or at rates that are multiples of each other. Only a single observation channel is needed.

**Derivation.** For one centered switcher, $E[X_{t+s}\mid X_t]=e^{-\lambda s}X_t$ and $X_t^2=v+bX_t$. For ordered times with total span $T$ the third cumulant is $vb e^{-\lambda T}$. For four ordered times $a\le b_0\le c\le d$ of span $T=d-a$ and middle gap $g=c-b_0$, conditional expectation at the last time gives a contribution $v^2e^{-\lambda[(b_0-a)+(d-c)]}$ in the fourth moment. Subtracting the three pairings cancels this term and gives

$$K_4(T,g)= v b^2 e^{-\lambda T}-2 v^2 e^{-\lambda(T+g)}.$$

Independent cumulants add and Gaussian cumulants of orders above two vanish. This proves the contrast and the more general identities $K_3(T)=\sum B_\lambda e^{-\lambda T}$ and $K_4(T,g)=\sum [C_\lambda-2S_\lambda e^{-\lambda g}]e^{-\lambda T}$ for any middle gap feasible at that span.

## Recovering the rates and their weights

If there are $r$ distinct rates, take $m_n=H_g(g+nh)$ for $n=0,\ldots,2r-1$ with $h>0$. These are power moments at nodes $q_\lambda=e^{-\lambda h}\in(0,1)$ with strictly positive weights $w_\lambda=S_\lambda(1-e^{-\lambda g})e^{-\lambda g}$. Form $H_0=(m_{i+j})$ and $H_1=(m_{i+j+1})$ for $0\le i,j<r$. The Vandermonde factorization gives $H_0=V\operatorname{diag}(w)V^\top$ and $H_1=V\operatorname{diag}(wq)V^\top$. Thus $H_0$ is positive definite and the generalized eigenvalues of $(H_1,H_0)$ give all the nodes. Recover $S$ by solving for $w$; recover $B$ and $C-2S$ from $r$ lags of $K_3(T)$ and $K_4(T,0)$ using the same nodes. This identifies the rates within the hypothesized finite $r$-rate model. If a bound $r\le R$ is known, the $R\times R$ unshifted Hankel matrix $(m_{i+j})_{0\le i,j<R}$ needs $2R-1$ values, $m_0,\ldots,m_{2R-2}$. Its exact rank equals $r$ because the weights are positive and the distinct nodes give an $R\times r$ Vandermonde matrix of full column rank. To identify all nodes too, the leading $r\times r$ shifted pencil uses $m_0,\ldots,m_{2r-1}$, so one extra moment is needed in the worst case $r=R$. A zero rank means there are no positive-weight rates under this model. The exponential reconstruction step is the classical Prony/matrix-pencil method.

There is a finite-data conditioning check. If each of the $2r$ estimated moments is within $\epsilon$ of its population value and $\lambda_{\min}(\widehat H_0)>r\epsilon$, each ordered estimated generalized eigenvalue differs from its true node by at most $2r\epsilon/\lambda_{\min}(\widehat H_0)$ under the $r$-rate model. Both Hankel errors have operator norm at most $r\epsilon$. For every vector the true Rayleigh quotient is in $[0,1]$. Subtract the two Rayleigh quotients and apply minimax. Converting nodes near zero to decay rates can amplify this uncertainty. This is a deterministic bound conditional on moment errors; a laboratory record needs its own sampling uncertainties and bandwidth calibration.

## Exactly which statistics are compatible?

Repeated-time slices reconstruct candidate coefficients. To test compatibility, evaluate the full third cumulant at every ordered triple and the full fourth cumulant at every ordered quadruple, with the same recovered rates at all lags. For times $t_1\le\cdots\le t_j$ the third-order form depends on the span, and the fourth-order form depends on the span and middle gap as shown above. The residual covariance must also be positive semidefinite on every finite time set.

Assume that the full stationary second, third and fourth cumulants are given, the higher ones have the time forms above with the same finite list of rates, and $S_\lambda>0$. Let $R(t)$ denote the observed covariance. These cumulants are realizable by a finite independent two-state ensemble plus an independent stationary Gaussian process **if and only if** there are positive numbers $W_\lambda$ satisfying the following conditions.

1. If $W_\lambda=\sqrt{S_\lambda}$, require $C_\lambda=B_\lambda^2/W_\lambda$.
2. Otherwise require $W_\lambda>\sqrt{S_\lambda}$, $C_\lambda\ge0$ and $W_\lambda C_\lambda\ge B_\lambda^2$.
3. The function $R(t)-\sum_\lambda W_\lambda e^{-\lambda|t|}$ must be positive definite in the covariance sense (positive semidefinite on every finite set of observation times).

Here $W_\lambda$ is the total telegraph variance at that rate. Necessity follows from $\sum v_i^2\le(\sum v_i)^2$ and weighted Cauchy–Schwarz for $\sum v_i b_i$. A single mode is forced at equality in the first inequality.

For sufficiency at a rate, a single defect realizes case 1. In case 2 take $m=\lceil W^2/S\rceil\ge2$. There exist $m$ positive variances with sum $W$ and squared sum $S$: move continuously from equal variances toward $(W,0,\ldots,0)$ while keeping them positive. Choose biases $b_i$ of weighted mean $B/W$ and weighted variance $C/W-(B/W)^2$; one mean-zero vector and rescaling suffice. For each $(v_i,b_i)$ take centered levels $(b_i\pm\sqrt{b_i^2+4v_i})/2$ with the unique mean-zero probabilities. The two transition rates are $\lambda$ times the stationary probability of the destination state. Independent copies and a Gaussian process with the residual covariance give the asserted statistics. This also proves that at fixed $W$ the smallest possible multiplicity is $\lceil W^2/S\rceil$. Without $W$, any rate with $C>0$ requires at least $\lceil B^4/(S C^2)\rceil$ defects at that rate. Equal variances and equal nonzero biases attain this bound.

In particular, for one defect per rate all its two levels and switching rates, and the entire Gaussian covariance, are determined up to naming the states and choosing the overall DC resistance. Models passing these tests may still differ at higher orders.

## Same spectrum, demonstrably different mechanisms

Picinbono derived the ordered moments for the Poisson-redraw process and compared its covariance and fourth-order statistics with a telegraph signal. For a centered redraw law with variance $v$, third moment $m_3$ and fourth moment $m_4$, that identity gives $K_3=m_3e^{-\lambda T}$ and $K_4=(m_4-v^2)e^{-\lambda T}-2v^2e^{-\lambda(T+g)}$. The contrast used here follows by subtraction. Our contribution applies this identity to finite-rate recovery with a Gaussian background and gives a full-lag feasibility criterion and sharp multiplicity at coincident rates. [B. Picinbono, “Polyspectra of Ordered Signals,” IEEE Transactions on Information Theory 45 (1999), §III.C, equations (14)–(17)](https://doi.org/10.1109/18.796366)

At Poisson rate $\lambda$, redraw a centered variable from a symmetric probability law on $\{-2,0,2\}$ with probabilities $(1/8,3/4,1/8)$. It has variance one, fourth moment four, and covariance $e^{-\lambda |t|}$, exactly the covariance of a symmetric binary switcher with levels $\pm1$ and total rate $\lambda$. The Poisson refresh transition kernel is $e^{-\lambda t}I+(1-e^{-\lambda t})\mathbf1\pi$. Applying it gives $S=1,B=0$ in both examples, and $C=3$ for the three-level process versus $C=0$ for the binary one. The measured equal-time variance forces $1=R(0)\ge W\ge\sqrt S=1$. Only a single binary defect and zero Gaussian variance would be possible, which would require $C=0$. Hence **no** finite independent binary ensemble plus Gaussian background reproduces the three-level statistics through fourth order.

Sum independent copies over distinct logarithmically spaced $\lambda$ with equal variances. The same variance argument forces $W_\lambda=1$ at each rate. The two ensembles have exactly the same sum of Lorentzian spectra. With densely spaced rates this approximates $1/|\omega|$ away from the cutoffs, since the continuum integral is proportional to $[\arctan(\lambda_{\max}/|\omega|)-\arctan(\lambda_{\min}/|\omega|)]/|\omega|$. The fourth-order test still separates them. This is an experimentally testable distinction about the statistical mechanism.

## Temperature changes

Suppose there are at most $m$ distinct Arrhenius pairs $(a,E)$, each visible with positive variance at every measured inverse temperature $\beta$, with $\log\lambda=a-\beta E$ in fixed rate units. At $m+1$ distinct temperatures, the recovered **sets** of rates determine the set of Arrhenius pairs, even at crossings and without matching individual amplitudes across temperatures. Any spurious line would have to meet one of the true lines at each sampled temperature; each distinct line meets it at most once. Apply the same argument in both directions. This is an application of finite-projection tomography. Two temperatures can admit crossed assignments even for two defects. This corollary assumes an unchanged population and Arrhenius law across the temperatures.

## Checks and prior work

Run **python3 -B verify.py**. The standard-library script enumerates the full product Markov chain and adds a strongly colored Gaussian background by Wick contractions in rational arithmetic. It recovers three rates from six contrast lags, including a rate and its double, recovers the variances and biases and subtracts the correct background at seven lags. Separate fixtures verify the sharp multiplicity bound and the same-spectrum three-level example. See **verification.json**.

The broad-relaxation-time account of $1/f$ noise is classical. Higher cumulants of a filtered single telegraph signal, trispectrum reconstruction and four-spin correlations have been studied directly. The result here combines the positive central-gap contrast with an order-four compatibility criterion, including exact rate degeneracies and an arbitrary independent Gaussian covariance. The mathematical inversion uses established Vandermonde and finite-projection results. [Dutta and Horn](https://doi.org/10.1103/RevModPhys.53.497) · [Singh et al.](https://arxiv.org/abs/1804.03956) · [Ramon](https://arxiv.org/abs/1909.06424) · [Schad et al.](https://arxiv.org/abs/1407.6937) · [Finite-projection theorem](https://arxiv.org/abs/2201.07628)
