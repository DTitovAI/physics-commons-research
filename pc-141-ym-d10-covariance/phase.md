# YM-D10 · A bounded pressure cost and one reference limit

The aim is to remove the near-purity hypothesis in [the first sufficient test](transport.md). The following is a second, logically different route. It assumes one bounded comparison cost and a condition on the phases of **one** reference extraction. Agreement among different extractions is a conclusion.

## 1. Hypotheses in order

Use the separated real scalar probes $A,B$ of the preceding note, two independent replicas, and $W=(A_1-A_2)(B_1-B_2)/2$. Write $C_q=\lim_N C_{N,q}$ and consider a reference sequence $p_i$ with $L_{p_i}\to\infty$. Assume the native mesh limits in the preceding note and the same geometric conditions. Require the mesh limits of all marked products used below at every sufficiently large reference volume for each fixed displacement. Assume that after mesh removal the reference sequence has a common limiting hierarchy for all the finitely reflected and translated products used below at every fixed separation. Its mixed expectation is $\omega$, with $c_*=\omega(W)$ in the replicated theory. The calibrated token itself is unchanged. We use the following assumptions.

**Pressure.** For the geometric comparison from $s=s_{N,p_i}$ to $t=s_{N,q}$, at the reference coefficient $b_{N,p_i}$, let $H_{N;i,q}$ be the **single-copy** four-density expression (4) of [the first note](proof.md). Require only

```math
M=\limsup_{i\to\infty}\limsup_{q\to\infty}\limsup_{N\to\infty}H_{N;i,q}<\infty .
```

Only sufficiently large $q$ for each $i$ are relevant. This uses empty periodic integrals. A sufficient stronger estimate is bounded $G_s$ with $G_{ks}/k$ bounded in the same order, since (4) gives $H\le G_s+84G_{ks}/k$. No claim of vanishing pressure cost is made.

**Change of action and probes.** Let $J$ be the corresponding iterated upper limit of $\mathcal T_{N;p_i,q}$ of (5), or of another valid upper bound on the retuning error. For the convergence conclusion require $J=0$. The cost concerns the original pair, independently of the locations of its reflected copies.

**Reference phases.** Use a phase mixture $\omega=\int\omega_{\xi\eta}\,d\nu(\xi)d\nu(\eta)$, with independent phase draws in the replicas. Take $\omega_{\xi\eta}=\omega_\xi\otimes\omega_\eta$ on the two replicas, with the same phase in a given replica throughout a product. In the reference limit assume the microscopic images under the coordinate reflections implement the Osterwalder–Schrader reflected scalar words, with the appropriate reality condition. For each phase, use Euclidean covariance, positive time transfer in each coordinate, and clustering on the separated local words below. Assume the phase integrals represent the smeared readings and are finite. Equivalently for the argument one can assume directly the decreasing two-cluster formula used in §2. These properties must be justified for the chosen token and products. Fixed-volume convergence alone does not give them. See also [Rubtsov, identity (V)](https://raw.githubusercontent.com/rgbeast/ym-e10/cf9370ead8df2c8e1e7ce2a5202d0c4d8713e1ef/phase.tex) on phase variance for time-separated observables.

## 2. Bound by the spread of a single word

Set $m(\xi,\eta)=\omega_{\xi\eta}(W)$. Then

```math
\boxed{\displaystyle
 \limsup_{q\to\infty}|C_q-c_*|
 \ \le J + e^{M/8}
   \left(\int |m(\xi,\eta)-c_*|^{16}\,d\nu(\xi)d\nu(\eta)\right)^{1/16}.} \tag{8}
```

Proof. Translate the test pair together to fixed strictly positive coordinates in a half-cell. Let $X=W-c_*$. Add independent outward translations $D_1,\ldots,D_4$ along each positive axis before reflecting it in the four coordinate planes. At each fixed choice of translations the images are in the small torus for all sufficiently large $i$. Take integer translations in reference units. Translation invariance leaves the expectation on the large cube unchanged. Apply (4) with $Y=X$, followed by the triangle inequality for the retuning error. The product inside (4) is independent of $q$ at fixed $N,p_i$. Its mesh limit is taken at fixed $i$, and then the reference hierarchy gives its limit as $i\to\infty$. Taking the three upper limits in the order $N,q,i$ yields

```math
\limsup_q |C_q-c_*| \le J+e^{M/8}\left(\omega(X_4)\right)^{1/16},
```

where $X_4$ is the full reflected product. There are two copies in the pressure cost, explaining $2/16$. Existence of $C_q$ suffices, even if the auxiliary retuned or copied path has no separate limit. For a fixed translation the original action cost can always be used by translation invariance.

To justify separating all sixteen images, form $X_0=X$ at the initial positive offset. Recursively form $X_j$ by translating $X_{j-1}$ in coordinate $j$ through $D_j$ and multiplying by its reflection there. Translations in unused coordinates commute with the earlier reflections. In a fixed phase pair, for fixed earlier offsets, the resulting expectation is

```math
\omega_{\xi\eta}(X_j)
   =\langle v,e^{-2D_j H_j}v\rangle
   \ \downarrow\ |\omega_{\xi\eta}(X_{j-1})|^2 .
```

Here $v$ is the vector of the positive-side word including its initial clearance, and $H_j\ge0$ is the generator in that direction. The spectral limit is vacuum projection in the clustering component. This formula is applied to each individual phase pair, never to the mixed state as though it clustered.

Send $D_4$ to infinity first. The integrand is nonnegative, decreasing and dominated by its integrable initial value. The remaining integral has integrand $|\omega_{\xi\eta}(X_3)|^2$. Next send $D_3,D_2,D_1$ to infinity in that order. At each step the initial dominating power is integrable by the preceding step at that fixed offset. The powers are 2, 4, 8 and finally 16. This proves (8) without postulating a uniform simultaneous clustering rate or moving the translated supports before mesh removal.

## 3. A lower-order zero test

In the *one* reference hierarchy the test

```math
\lim_{D\to\infty}\omega\left((\theta_1 X_D) X_D\right)=0,\qquad
 X_D=\text{translate of }W-c_*\text{ by }D\text{ in direction 1}, \tag{9}
```

suffices, since the same two-cluster argument identifies the left side with $\int|m-c_*|^2$. Thus (9) forces the sixteenth moment in (8) to vanish. This test uses at most four original scalar insertions per replica. The derivation still uses the existence and properties of the higher separated readings. If $J=0$ and $M$ is finite, (9) proves the full-sequence limit for this pair even if the mixed state fails to cluster for other observables. The argument can be repeated for each small separated pair. A reference extraction can be shared across pairs, but uniqueness of the entire hierarchy is not needed.

In terms of the single-phase means $a_\xi,b_\xi$ of the probes and their connected covariance $c_\xi$,

```math
m(\xi,\eta)=\tfrac12[c_\xi+c_\eta+(a_\xi-a_\eta)(b_\xi-b_\eta)] .
```

The last product is essential. Phase-wise clustering or equality of all $c_\xi$ alone will not discharge (9). With continuous phase readings and full support, constancy almost everywhere of this formula implies constancy on the diagonal, hence equality of the $c_\xi$. For smeared copies of one scalar with nonzero test integrals, translation invariance then forces equality of that scalar's one-point value as well. The method is sufficient and may demand more than convergence of the mixed pair.

## 4. Scope and a strict comparison of the tests

A decoupled sector with a global bit constrained to be identical across every edge multiplies every nonempty torus partition function by two when counting configurations. Equivalently the transfer has two identical sectors. It adds $\log2$ to $d_s$ and $G_s$, up to bulk constants cancelling from both. This destroys the near-purity test regardless of side. It leaves $M$ finite if it was finite and does not alter (9) for probes blind to the bit. This is an abstract example distinguishing the sufficient tests. It is not an SU(2) configuration or a claim about the vacuum multiplicity of that theory.

For a contrasting test take the probe value in each component to be the constant bit with equal weights. Each phase has zero connected covariance, yet $m$ takes the values 0 and $1/2$ equally often, $c_*=1/4$, and (9) gives $1/16$. This mixed example already has a volume limit, so failure of (9) is not evidence against convergence.

For the physical family there is presently no proof here of bounded $M$, of vanishing retuning cost, or of (9) in a suitable extraction. Compatibility of the fixed label with the normalized stress trace remains open.
