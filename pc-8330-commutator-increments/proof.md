# When early local commutator increments certify the spectral form factor

## 1. What is to be diagnosed

[Physics Commons PC-8330](https://openrsi.foundation/openrsi-physics/commons/p/PC-008330/) asks for conditions and probes under which growth between transients and saturation diagnoses random-matrix-like spectral correlations. We use the time-resolved growth curve, specifically its successive increments. A fitted exponential rate or growth exponent alone is insufficient. The result is a sufficient **finite-data criterion with abstention**, including a realization with one end spin in an interacting nearest-neighbor chain of each finite length. The cost can be prohibitive.

Fix a known invariant sector of dimension $D\ge2$ with spectral diameter at most $W$. Use the whole sector as energy range. The state $\rho$ is stationary and supported there and the local Hermitian probes preserve it (the sector). Arbitrary weights of $\rho$ are allowed subject to the data test. Define

$$
 C(t)=\operatorname{tr}\rho [A(t),B]^\dagger[A(t),B],\qquad
 A(t)=e^{itH}Ae^{-itH}.
$$

Fix the spectral comparison in advance. For instance use bins $l$, smoothing probability measures $\mu_l$ of finite first absolute moment, a specified smooth density subtraction $L_l$, and the symmetry-appropriate random-matrix targets $R_l$ and tolerances $\tau_l$ for

$$
 K_l=\frac{1}{D}\left[\int |\operatorname{tr}e^{-itH}|^2\,d\mu_l(t)-L_l\right].
$$

Here the trace is on that sector. An ensemble average of the raw terms can also be taken after reconstruction of each member. The smooth density, sector selection, calibration and comparison convention must be supplied independently. We recover the unweighted gap statistic. We do not infer a symmetry class, unfold unknown levels or certify all higher correlation functions.

## 2. The test

Set

$$
 N=2D(D-1)+2D\binom{D-1}{2}+6\binom{D}{4}.
$$

Take $2N+1$ samples $C(t_0+jh)$ in the proposed growth window after microscopic transients and before saturation, with $h>0$, $2Wh<\pi$. A constant unknown offset is allowed. The later times used in the **spectral** comparison need never be observed in the commutator. Let $y_j$ be the $2N$ consecutive differences. Form

$$
 H_N=(y_{j+k})_{0\le j,k<N},\qquad v=(y_{j+N})_{0\le j<N}.
$$

1. Require $H_N$ invertible. Solve $H_N c=-v$. Take the roots of $p(z)=z^N+\sum_{k=0}^{N-1} c_k z^k$. Recover frequencies by principal arguments divided by $h$. Require $N$ distinct unit roots with frequencies in $[-2W,2W]\setminus\{0\}$ in the exact model.
2. Adjoin the single frequency zero. Mark a nonzero frequency $f$ if **no** two distinct other frequencies $r,s$ have $2f=r+s$. Require $D(D-1)$ marks.
3. If either test fails, abstain. Otherwise the marked frequencies form a set $T$ and the exact raw statistic, at **every** time, is

$$
 |\operatorname{tr}e^{-itH}|^2=D+\sum_{f\in T}e^{it f/2}.
$$

Apply the fixed connected-statistic prescription. In particular this gives both positive and negative decisions on agreement within the specified tolerances. Section 4 gives one-sided checks for errors. Measurement validity and the structural sector assumptions remain part of the premises.

### Proof

Diagonalize $H,\rho$ simultaneously. Every term in the squared commutator trace contains two evolved matrices. Thus each frequency is $m\cdot E$ for a balanced integer vector ($\sum_i m_i=0$) of positive mass $\sum_i(m_i)_+\le2$. This also covers cancellation to one gap or zero. There are at most $N$ nonzero frequencies. Count ordinary gaps, doubled gaps, two equal versus two distinct indices in either orientation, and oriented partitions of four distinct indices into two pairs. This gives the four terms of the count, with the first two combined. Differences remove zero. Every surviving node $z=\exp(ih m\cdot E)$ has coefficient equal to the original Fourier weight times the starting phase and $z-1$.

For $r$ distinct visible nodes, $H_N=V\operatorname{diag}(a)V^T$, with $V_{jk}=z_k^j$ and $a_k$ the increment coefficients. Invertibility forces $r=N$. Thus every permitted nonzero index vector occurs with a nonzero coefficient, none coincide, and none collapse to zero. The monic polynomial with the nodes as roots satisfies the recurrence, hence equals $p$. The bandwidth assumption prevents aliasing. This is the classical Prony step.

In the full set, an ordinary gap is the midpoint of zero and its double. A non-doubled mass-two mode $E_i+E_k-E_j-E_l$ is the midpoint of the doubles of $E_i-E_j$ and $E_k-E_l$. Cancel common indices first. The endpoints are distinct because their index vectors differ and the frequency count is saturated. Thus **only** doubled gaps can be marked. There are exactly $D(D-1)$ possible doubled gaps. The required count certifies them all even without any prior nonresonance guarantee. Halving gives each signed off-diagonal gap with its correct multiplicity, proving the formula. No signs, amplitudes or relative sizes of eigenvector weights are required beyond visibility.

## 3. Local many-body realization at every finite size

Here are explicit dynamical sufficient conditions making the two tests succeed for exact data in any nonempty open sampling window. Require no zero energy relation for a nonzero balanced integer vector of positive mass at most eight. Then the mode count cannot have collisions. A doubled gap cannot be an accidental midpoint because the resulting relation would have positive mass at most eight. Nor can its vector be a formal midpoint of two different allowed vectors, since its $+2$ and $-2$ coordinates are both extremal. It remains to show that all the nonconstant lines really can occur for a local probe.

Consider real open spin chains

$$
 H_m=\sum_{j=1}^m(h_j Z_j+k_j X_j)+\sum_{j<m}\epsilon_j Z_j Z_{j+1},
 \qquad A=B=Z_m,\qquad \rho=I/2^m .
$$

Use the full space with no imposed unitary symmetry. We show existence of nonempty open parameter sets for every $m$ with nonzero couplings. This does not assume or prove random-matrix statistics for these sets.

In a real energy basis $A$ is a symmetric involution. Write $C=2-2F$, with
$F=D^{-1}\operatorname{tr}(A(t) A A(t) A)$. A mass-two line in $F$ collects products $A_{ij}A_{jk}A_{kl}A_{li}/D$ with the two positive and the two negative labels separately permuted. The products are identical by symmetry, hence nonzero when all matrix entries are nonzero. For a simple gap $E_u-E_v$, write $D_A=\operatorname{diag}(A_{ii})$. Its coefficient in $F$ is

$$
 \frac{4 A_{uv}}{D}\left[(A D_A A)_{uv}
 -\frac{A_{uv}}{2}(A_{uu}^2+A_{vv}^2)\right].
$$

Indeed a repeated spectator label distinct from $u,v$ contributes four orderings and either endpoint contributes two. We will ensure this bracket is nonzero as well.

Start with a single tilted field having both coefficients nonzero. Its energy basis gives nonzero entries and two different diagonal entries for $Z$ and nonzero first and second harmonics. Inductively suppose the old boundary $Z$ has all entries nonzero and distinct diagonals and the old spectrum satisfies the relation condition. Append one spin with terms $\epsilon Z Z_{\rm new}+h Z_{\rm new}+kX_{\rm new}$. Here $h$ denotes a field only in this construction. At $k=0$ the two blocks have eigenvalues $\lambda_i^\pm\pm h$, where $\lambda_i^\pm$ refer to the old $H\pm\epsilon Z$. Write $V_{ij}$ for the real overlaps between their two eigenbases.

For small nonzero $\epsilon$, all $V_{ij}$ are nonzero. Diagonal overlaps tend to one and off-diagonal ones have first derivative of magnitude $2|Z_{ij}/(E_i-E_j)|$. All cross differences $\lambda_i^+-\lambda_j^-$ are distinct. Off-diagonal differences are separated at zero, and diagonal ones split with slopes $2Z_{ii}$. Fix such an $\epsilon$ and put $d_{ij}=\lambda_i^+-\lambda_j^-+2h$.

Avoid the finitely many poles $d_{ij}=0$. At $k=0$ every eigenvalue is then simple. In any proposed balanced eigenvalue relation with coefficients $c_i^+,c_j^-$ the second-order coefficient in $k$ is

$$
 \sum_{ij}(c_i^+-c_j^-)V_{ij}^2/d_{ij}.
$$

Indeed the first-order eigenvector correction in the opposite block is $kV_{ij}/d_{ij}$ for the plus state, with the negative sign for the minus state. Inserting it back gives the displayed energy shift. Every denominator has its own simple pole in $h$. Identical vanishing would force all coefficients equal, hence zero by balance. There are only finitely many relations up to mass eight. Choose $h$ off their finite exceptional sets.

The new boundary $A=Z_{\rm new}$ between opposite blocks has leading term $-2k V_{ij}/d_{ij}$. Within the plus block its off-diagonal entries have leading term

$$
 -2k^2\sum_j V_{ij}V_{i'j}/(d_{ij}d_{i'j})\quad(i\ne i').
$$

This follows from $A=I-2\Pi_-$ in the original spin decomposition. The diagonal entries are $1-2k^2\sum_j V_{ij}^2/d_{ij}^2+O(k^3)$. The minus block follows using $A=-I+2\Pi_+$, with the block indices interchanged. Each off-diagonal coefficient has a nonzero simple pole. Differences between diagonals in one block have nonzero double poles. Exclude also the finitely many zeros of these rational functions when choosing $h$.

Finally for opposite blocks the bracket in the simple-gap formula is $A_{uv}+o(k)$, since the two endpoint terms of $A D_A A$ give $2A_{uv}+o(k)$. In the same block of sign $s$ the bracket is $3A_{uv}+o(k^2)$. Indeed the endpoints again give $2A_{uv}+o(k^2)$ before subtraction. The other terms of that block are $O(k^4)$, and orthogonality of the two rows gives $\sum_{p\ {\rm opposite}} A_{up}A_{pv}=-2sA_{uv}+o(k^2)$. Weighting by the opposite diagonals adds another $2A_{uv}+o(k^2)$. The endpoint subtraction removes $A_{uv}+o(k^2)$. This proves visibility for every gap. With the finite exceptional choices removed, sufficiently small nonzero $k$ achieves all strict conditions simultaneously. Continuity gives openness and completes the induction.

This construction supplies true many-spin examples with a single boundary Pauli probe. It does not guarantee that a particular experimental window is available or well conditioned. If a rising interval is required, every such nonconstant analytic commutator starting from zero has an initial increasing interval. Any further specified post-transient interval is an input to the test.

## 4. A certificate with measurement errors

Assume the observed samples differ from a signal in the stated model by a common offset and errors of absolute value at most $\eta$. Use hats for data-derived quantities. The Hankel error in operator norm is at most $2N\eta$ by the Frobenius bound and the column error is at most $2\sqrt N\eta$. Require $\sigma=\sigma_{\min}(\widehat H_N)>2N\eta$. Thus the exact Hankel matrix is invertible. Subtracting the two systems gives

$$
 \|c-\widehat c\|_2\le
 r=\frac{2\sqrt N\eta+2N\eta\|\widehat c\|_2}{\sigma-2N\eta}.
$$

One can use a certified lower bound for $\sigma$. If the computed solve has residual, add its norm in the numerator and use the computed coefficients in place of the hatted coefficients throughout.

Choose distinct approximate nodes $z_j$ and disjoint disks of radii $\rho_j$ about them avoiding the negative real axis and zero. Let $q_0(z)=\prod_j(z-z_j)$ with vector of lower coefficients $u$. Require, for each $j$,

$$
 \rho_j\prod_{l\ne j}(|z_j-z_l|-\rho_j)>
 (r+\|\widehat c-u\|_2)
 \left(\sum_{k=0}^{N-1}(|z_j|+\rho_j)^{2k}\right)^{1/2}.
$$

On its boundary the left side bounds $|q_0|$ from below and the right bounds $|p-q_0|$ from above. Rouché's theorem isolates one exact root per disk. Enclose principal phases divided by $h$ in disjoint intervals $I_j$ avoiding zero. For instance use center $\arg z_j/h$ and radius $\arcsin(\rho_j/|z_j|)/h$. Adjoin $[0,0]$. Mark $i$ only if $2I_i$ is disjoint from $I_j+I_k$ for every pair of distinct other indices. Require the full count as before. Use rigorous bounds on these operations, or abstain.

If each marked center has frequency error at most $b_i$, taking the real part of the reconstructed statistic gives

$$
 |\widehat K_l-K_l|\le
 \frac{\sum_{i\ {\rm marked}} b_i}{2D}\int |t|\,d\mu_l(t)+
 \frac{|\widehat L_l-L_l|}{D}.
$$

This follows from the Lipschitz bound for a phase. Add any integration and target errors. Certify agreement if the estimated discrepancy plus the bound is at most $\tau_l$ in every bin, and disagreement if the estimated discrepancy minus the bound exceeds $\tau_l$ somewhere. Otherwise give no decision. For a sequence of sizes convergence to a target follows if both the observed discrepancies and these bounds vanish in the chosen comparison norm.

## 5. Cost and false positives

The number of samples is of order $D^4$. Even this understates the precision issue. In the exact Hankel matrix take the unit vector of coefficients of $(z-1)^{N-1}$ normalized by $\sqrt{\binom{2N-2}{N-1}}$. Multiplying by the Vandermonde decomposition gives

$$
 \sigma_{\min}(H_N)\le
 \frac{\sqrt N\,(\sum_j|a_j|)(2Wh)^{N-1}}{\sqrt{\binom{2N-2}{N-1}}}.
$$

Here $a_j$ are the increment coefficients. For bounded probes their sum of absolute values grows at most polynomially in $D$ by expanding four traces into four-index products. Crowding the samples into a short window can therefore force extremely high precision for this certificate. In the exact setting, for each strictly passing example the invertibility, disk and exclusion tests also pass at some positive error tolerance by simplicity and finite separation.

There is a direct obstruction to unrestricted inference. Tensor any probe system with a spectator spin and act trivially on it with both probes. At infinite temperature the entire curve is unchanged under arbitrary changes to the spectator field. The squared trace acquires a factor $4\cos^2(t\Delta/2)$ for spectator gap $\Delta$. This applies also to a probe system displaying saddle-induced growth. With the full dimension used for the test the Hankel count fails. If the spectator gives an extra symmetry, remove the exact decoupling by a generic local perturbation $V$ of norm $\epsilon$ while keeping the infinite-temperature state. Duhamel's formula gives

$$
 |C_V(t)-C(t)|\le16 |t|\epsilon\|A\|^2\|B\|^2,\qquad
 \left||\operatorname{tr}U_V(t)|^2-|\operatorname{tr}U(t)|^2\right|\le2D^2|t|\epsilon .
$$

Indeed each unitary varies by at most $|t|\epsilon$ in norm. For two tilted spins one may vary the second gap between two values and add nonzero generic fields and a nearest-neighbor interaction as in Section 3. The full-space raw spectral contrast persists at fixed time while the two early curves can be arbitrarily close. The open-chain nondegeneracy conditions can even be achieved arbitrarily near these decoupled limits by the same finite exceptional-set argument. This illustrates lack of a uniform precision guarantee. An exact decoupled comparison uses the whole direct product, not a putative irreducible sector of the spectator symmetry.

In particular an integrable unstable saddle does not earn a positive decision by its exponential growth. Either the separation and visibility checks fail, or the reconstructed comparison has exactly the same verdict, within certified errors, as the specified spectral test on that system. If a chaotic system has no exponential window the same implication holds using nonexponential increments. A passing test certifies agreement only for the specified statistic, even if an integrable spectrum happens to match some selected bins. This is a conditional solution for resolved growth data. Simple diagnostics from growth exponents, generic experimental efficiency, and a derivation of random-matrix universality are outside its scope.

## 6. Reproduction

Run check.py with Python 3 and assertions enabled. For a one-spin example take a Pauli probe tilted relative to a unit-gap field with squared transverse component $1/4$. Then $C(t)=4[1-(3/4+\cos(t)/4)^2]$. At $t=jh$ for $j=1,\ldots,9$ and $h=2\arctan(1/8)$, all increments are positive. The script uses rational arithmetic for the recovered polynomial and disk inequalities at sample error $10^{-20}$ about these data. The second example enumerates all four-index products in a two-spin Householder energy basis and tests the midpoint filter. The last checks hidden spectral weight and collisions. These are examples alongside the analytic all-length construction. See review.md for antecedents, tests and scope.
