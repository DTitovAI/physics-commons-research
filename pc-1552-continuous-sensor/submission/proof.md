# A regular optical sensor beats every exceptional tuning of a continuously pumped saturating device

Denis Titov · Independent researcher · [PC-1552](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1552)

## 1. Result and meaning of the comparison

Consider the two resonators, atom pump and collection channel below. The real exchange coupling $g\ge0$ is tunable. The unknown shift is $\delta$, locally at zero. We calibrate the optical response by weak coherent excitation about the stationary operating state. We sense in a fixed-duration experiment with the same generator, resetting and loading the probe before each shot. The collected modes are the final releases of both resonators, with fixed collection efficiency, together with an optional idle reference. The pump record and intermediate losses are inaccessible.

**Theorem.** For the specified device there is a visible second-order exceptional point (EP) near $g=4.967148711$. It unfolds under either coupling or frequency detuning. The accessible symmetric logarithmic derivative (SLD) quantum Fisher information $F$ at fixed observation time and budget satisfies
$$
 \begin{aligned}
  F(1/5,\psi_*)&>0.1917,\\
  \sup_{\rho} F(g,\rho)&<0.1881\quad\text{at every optical EP}.
 \end{aligned}                                                               \tag{1}
$$
The second line allows every probe with exactly one **mean** signal photon, at most two signal photons, and arbitrary idle reference. The first uses a particular probe in the same class. The coupling $1/5$ is regular. Section 4 gives the QFI for arbitrary tuning and input as a finite matrix formula. Sections 5–6 prove (1), including a reproducible integer certificate for the strict inequalities.

Here an optical EP concerns the linear field response, in the charge-one sector reached by infinitesimal coherent displacement and its conjugate. We bound a superset of all such couplings, including possible coincidences that may be dark or semisimple. We do not infer that a repeated root alone is an EP.

Thus even retuning the **input** at an EP cannot match the displayed regular shot. At a fixed known operating point the SLD measurement is allowed on the joint accessible system. For a single local parameter it realizes the QFI, so the strict gap has a local precision interpretation. This is a specific matched-resource comparison. It makes no universal assertion about all lasers, other readout ports or controls during sensing.

## 2. Model including the pump fluctuations

Use dimensionless time with the energy decay rate of resonator A set to 1. Let $a,b$ annihilate in A and B, $N_A=a^\dagger a$, $N=N_A+b^\dagger b$. Both loss reservoirs are in vacuum. Excited two-level atoms arrive independently as a Poisson process of rate $W=50/9$. Each atom undergoes the following collision in normalized oscillator coordinates:
$$
 |n,m,e\rangle\longmapsto u_{nm}|n,m,e\rangle+v_{nm}|n+1,m,g_{\rm at}\rangle .
$$
Use $(u,v)=(4/5,3/5)$ for $(n,m)=(0,0),(0,1)$, $(7/11,6\sqrt2/11)$ for $(1,0)$, and $(1,0)$ as the coefficient pair for $n+m\ge2$. Complete each doublet by the real orthogonal rotation, leaving unpaired vectors fixed. These are number-dependent rotations with an engineered hard saturation in the **total** two-mode population. Their direct sum is a unitary. Tracing out the atom gives $\Phi$ with diagonal Kraus operator $u$ and raising Kraus operator $|n,m\rangle\mapsto v_{nm}|n+1,m\rangle$. The emission probability increases from $9/25$ in vacuum to $72/121$ for one A photon and is zero at saturation. For the vacuum-to-one-A coherence the field multiplier per atom is $28/55+36/55=64/55$. Thus the instantaneous small-signal A gain including loss is $W(64/55-1)-1/2=9/22$ in the absence of exchange and detuning.

Averaging the zero- or one-arrival evolution to first order in the time step gives
$$
 L_\delta(\rho)=[g(b^\dagger a-a^\dagger b)+i\delta N_A,\rho]
       +\mathcal D[a]\rho+20\mathcal D[b]\rho+W(\Phi(\rho)-\rho),              \tag{2}
$$
where $\mathcal D[c]\rho=c\rho c^\dagger-\{c^\dagger c,\rho\}/2$. Both random arrival times and unobserved atomic outcomes are included. No expansion about a mean gain is used in the information calculation. The invariant subspace $N\le2$ for sensing follows exactly from the collision law, without a numerical photon cutoff.

Take $T=7/10$, giving mean incident pump count $WT=35/9$ with the same full Poisson law for each tuning. This fixes incident pump resources. Energy actually transferred can depend on the state. Dump both modes once at $T$, each through vacuum attenuation of transmissivity $\eta=4/5$. There is no intermediate monitoring, feedback or control. The regular probe is
$$
 |\psi_*\rangle=\sum_{j=0}^2\sqrt{p_j}\,|j,0\rangle|r_j\rangle,\qquad
                (p_0,p_1,p_2)=(39,22,39)/100,                               \tag{3}
$$
with orthonormal tags. They can even be reference number states $|2-j\rangle$, giving two photons in total. The upper bound gives all tunings unrestricted idle references. The physical input restriction is on signal modes in the device.

## 3. Linear response and certification of an observable EP

At zero detuning the stationary state is supported on $N\le2$. For example the balance of probability above level two has only downward flux through its boundary, and applying the same argument at successive levels eliminates the whole tail. In the invariant finite sector a stationary state exists by time averaging. At $g>0$ each stationary support is invariant under the jump operators and the no-jump drift. Indeed, projecting stationarity onto its kernel first gives a sum of positive jump terms that must vanish, then the off-diagonal block gives drift invariance. Apply this with the atom Kraus operators scaled by $\sqrt W$ and the two loss operators. Repeated lowering of a highest occupied component gives the vacuum. The pump jump then gives the one- and two-A states. Exchange in the drift, after subtracting already known components, gives the remaining states. Full support implies uniqueness by subtracting a maximal positive multiple of one stationary state from another and normalizing the singular remainder. At $g=0$ B decays to vacuum and the A populations form an irreducible three-state birth-death chain with the same support argument on that subspace. Phase covariance and uniqueness imply that the stationary state has charge zero.

A dyad has charge equal to ket number minus bra number. The generator preserves it. For exact arithmetic use unnormalized monomial vectors $|n,m)=(a^\dagger)^n(b^\dagger)^m|0\rangle$. Creation has coefficient 1, annihilation the occupation, and the atom's raising coefficient at $(1,0)$ is now $6/11$. On a diagonal dyad the trace weight is $n!m!$.

The positive-charge component of the coherent kick is $[a^\dagger,\rho_{\rm ss}]$, read out by $\operatorname{Tr}(a\,\cdot)$. Its invariant response space has dimension **20**, including the 12 dyads with ket number three and bra number two above the 8 lower dyads. Generation of those upper dyads by the calibration kick must be allowed even though the sensing probe has lower support. The upper block feeds the lower one by loss. Its diagonal dynamics comes from ket and bra drifts, since the pump acts trivially there. The single-particle drift has diagonal $-1/2,-10$ and off-diagonals $\pm g$, with eigenvalues $-21/4\pm\chi$, $\chi^2=(19/4)^2-g^2$. Adding five such eigenvalues on the symmetric powers of degrees three and two gives
$$
 \det(zI-L_{\rm field})=f(z,g)q_1^3q_3^2q_5,\qquad
 q_j=(z+105/4)^2-j^2\chi^2,                                                   \tag{4}
$$
where $f$ is the degree-eight characteristic polynomial of the lower block. For $\chi\ne0$ the upper block is diagonalizable even where its eigenvalues have permanent multiplicities.

Consequently a defect is possible only at a zero of the discriminant of $f$, a zero of one of the three resultants of $f$ with $q_j$, or $g=19/4$. Indeed outside this list both diagonal blocks are semisimple with disjoint spectra, so the off-diagonal block can be removed by a Sylvester equation. The conjugate response contributes no further couplings. Exact real polynomial isolation in check.py gives respectively $4,4,3,3,1$ distinct positive roots with disjoint rational intervals of width at most $10^{-65}$. None is zero or $1/5$. These **15 candidates** are used in the information bound, without dropping possible dark modes.

For the discriminant root $4.96<g<5$, the penultimate polynomial subresultant of $f,\partial_z f$ is linear in $z$ with nonvanishing leading coefficient there. It gives their common root $z\simeq-5.637385784$. Rational interval evaluation certifies nonzero $\partial_z^2 f,\partial_g f,\partial_{i\delta}f$ there, the last derivative obtained by the diagonal occupation insertion in (2). These checks give a double root with square-root splitting. There is no common upper root at that coupling.

We also verify its optical weight. Write $A$ for the 14-dimensional charge-zero generator with its vacuum row replaced by the trace, $e_0$ for the corresponding unit vector, $B$ for the kick, $C$ for the readout and $H=zI-L_{\rm field}$. The stationary vector is $A^{-1}e_0$ since the omitted equation follows by trace preservation. The determinant of
$$
 \begin{pmatrix}A&0&e_0\\-B&H&0\\0&C&0\end{pmatrix}
$$
equals $-\det(A)\det(H)CH^{-1}BA^{-1}e_0$ by elimination and polynomial continuation. Both $A$ and this bordered matrix are invertible at the root. The code checks $\|M_0^{-1}\|_\infty\sup\|M-M_0\|_\infty<1$ for each affine matrix around a rational center of the isolating box. Thus the transfer function has an uncanceled pole of order two, establishing an observable second-order EP.
## 4. Determining the accessible QFI

Let $\Lambda_\delta$ be (2) evolved for $T$ followed by the two attenuators. In the normalized basis of six signal states form its **unnormalized** Choi matrix $J_\delta$ with input first. Thus the $(r,s)$ block is $\Lambda_\delta(|r\rangle\langle s|)$. Write $J=J_0,\ \dot J=iD$. Here $J$ is real symmetric and $D$ real skew. In monomial coordinates the top two blocks of the joint exponential
$$
 \exp\left[T\begin{pmatrix}L_0&V\\0&L_0\end{pmatrix}\right],
 \qquad V_{xy,xy}=x_A-y_A
$$
give the evolution and derivative divided by $i$ before collection. This follows by differentiating the exponential under its integral. For attenuation, losing $p,q$ from the dyad with indices $(a,b),(c,d)$ leaves $x=(a-p,b-q)$ and $y=(c-p,d-q)$. In these coordinates the multiplier is
$$
 {a\choose p}{c\choose p}p!\,{b\choose q}{d\choose q}q!\,
 (1-\eta)^{p+q}\eta^{(|x|+|y|)/2}.
$$
For input indices $r,s$ multiply by $\sqrt{x!y!/(r!s!)}$ to restore normalized coordinates, with $x!=x_A!x_B!$ and $|x|=x_A+x_B$. These expressions follow by the vacuum beam splitter map on normalized number states and changing basis.

Write any pure input as $\sum_r M|r\rangle_{\rm ref}|r\rangle_{\rm sig}$, where $M$ is a map from a six-dimensional copy of the signal input to the actual reference. Then $\operatorname{Tr}M^\dagger M=\operatorname{Tr}NM^\dagger M=1$. With $K=M\otimes I$, the accessible state and derivative are $\sigma=KJK^\dagger$ and $\dot\sigma=iKDK^\dagger$. The answer for that probe is
$$
          F=2\sum_{\lambda_i+\lambda_j>0}
            \frac{|\langle i|\dot\sigma|j\rangle|^2}{\lambda_i+\lambda_j},      \tag{5}
$$
where $\sigma|i\rangle=\lambda_i|i\rangle$. Indeed this solves the SLD equation entry by entry. For mixed inputs apply the channel and derivative linearly before using (5). To upper bound all inputs it suffices to purify, since discarding a reference can only reduce the available measurements. The formula includes all unobserved jumps. No conditioning on an atomic outcome or a photon survival event occurs.

## 5. Bounding every probe without sampling probes

We detail a certificate for (5). At a candidate coupling let $J\succeq\mu I$ and choose any real matrix $Y$ of the same size as $J$. Define
$$
 E=D-(YJ-JY^T)/2,\qquad B_Y=\operatorname{Tr}_{\rm out}(YJY^T).
$$
Then
$$
 \sqrt F\ \le\ \sqrt{\operatorname{Tr}(M^\dagger M B_Y)}
                  +\|E\|_F/\sqrt\mu .                                        \tag{6}
$$
Here the subscript $F$ on a norm denotes the Frobenius norm. To see this write $\sigma=\Psi\Psi^\dagger$ with $\Psi=K\sqrt J$. A factor variation producing the derivative is
$$
 \dot\Psi=\tfrac i2 K(Y\sqrt J+EJ^{-1/2}).
$$
The derivative is $\dot\Psi\Psi^\dagger+\Psi\dot\Psi^\dagger$ by skew symmetry of $E$. If $L$ is the SLD, then $F=\operatorname{Tr}L\dot\sigma\le 2\|L\Psi\|_F\|\dot\Psi\|_F$ and $\|L\Psi\|_F^2=F$. Apply the triangle inequality and $\|K\|\le1$. The same calculation bounds the change in $\sqrt F$ when dropping the residual by $\|E\|_F/\sqrt\mu$, since (5) defines a squared seminorm in the variation at fixed state.

For the upper bound the program verifies $\mu=10^{-10}$ and $\max |E_{ij}|<10^{-13}$, so the correction is at most $3.6\cdot10^{-7}$. The rounded version of $B_Y$ is block diagonal by input number and differs in operator norm from the true one by less than $10^{-14}$. With subscripts denoting the three number blocks of the rounded matrix it satisfies
$$
          \lambda_{\max}(B_1)<0.188,\qquad
          \lambda_{\max}(B_2)+B_0<0.376.                                      \tag{7}
$$
The probe probabilities on the zero- and two-photon spaces are equal by the mean constraint. Thus (7) bounds the squared first term in (6) by $0.188+10^{-14}$, implying the second line of (1). This includes coherences, two-mode entanglement and arbitrary reference tags.

For the fixed probe (3) restrict the input index of the Choi matrix to $00,10,20$. Put $M=\operatorname{diag}(\sqrt{p_j})$ on these inputs. Choose $Y$ with $K^2Y$ skew symmetric exactly. Then $iKYK^{-1}$ is Hermitian and is the SLD for the variation omitting $E$. Its squared norm in the state is exactly $\operatorname{Tr}(M^\dagger M B_Y)$. The two-sided version of (6) now gives a certified lower as well as upper bound. The computed QFIs at $g=1/5$ and the verified double pole are respectively $0.191892491$ and $0.016047281$, each to within $10^{-6}$. In particular (1) holds. The latter small number is for the fixed probe only.

## 6. Details of the finite certificate

The proof uses the companion program check.py with assertions enabled. The following describes how to reproduce or independently implement its bounds.

* Isolate the real roots of the univariate rational polynomials in (4) and Section 3. Use separate charge blocks of the joint exponential, of dimensions at most 28. Evaluate its argument divided by 128 at a rational endpoint, stored in units of $1/U$, $U=10^{47}$. The entry uncertainty is at most two units, including the coupling interval. The row-sum norm is below 1 after this allowance.
* Use Taylor terms through order 55, then square seven times. In integer units the row-sum error of the next term is at most $(eU+2m\|Z\|_\infty)/(Uj)+m$ for previous stored term $Z$, its error $e$, block dimension $m$ and new order $j$. This follows by subtracting products, using the norm bound 1 for the exact argument and allowing one rounding unit per entry. Add $3U/56!$ for the tail. For a stored sum $S$ with error $e$, the next error under squaring is bounded by $(2\|S\|_\infty+e)e/U+m$. Round error bounds upwards. Each final exponential error is below $10^{-32}$ in physical units.
* Apply the rational parts of the attenuation map, using integer square roots for the remaining factors. Check entrywise enclosures of radius $10^{-25}$ for $J,D$ including the final rounding. The known symmetry and charge restrictions apply to the exact matrices. Check positive definiteness by fraction-free leading minors in each block after subtracting $10^{-10}I$ and an additional $36\cdot10^{-25}I$ from the stored Choi matrix. This additional allowance bounds the operator error even for the entire matrix.
* To generate a trial $Y$, select positive weights on the active inputs. Solve the linear residual equations for a skew matrix with rows equal to the corresponding weight times the rows of $Y$. For (3) use proportional weights $39,22,39$. For (6) on all inputs in order $00,10,01,20,11,02$ use $384,232,1,384,1,1$ when the candidate is below 1 and $360,280,1,360,1,1$ otherwise. These auxiliary weights impose no constraint on the actual input. Floating point elimination only proposes entries. Round a common multiplier for each off-diagonal pair to units of $10^{-19}$ and multiply by the opposite weight with opposite signs. The weighted skew relation is exact.
* Certify the residual bound with integer products, adding $(1+\|Y\|_\infty)10^{-25}$ for entry errors. For $B_Y$ the allowance $36\|Y\|_\infty^2\,10^{-25}$ accounts for six output terms per entry and six input rows, using the maximum absolute row sum norm. Check (7) by positive leading minors and the fixed-probe value by a rational trace. The reported centers for (3) lie between zero and one, so the stated error on the square root, matrix error and display rounding together contribute less than $10^{-6}$ to the QFI.

The finite arithmetic certifies properties of this mathematical model. Calibration about stationarity and transient sensing use different initial conditions. Other collection policies, a fixed absorbed-energy constraint or removing the signal cutoff from the allowed probes are separate questions. See review.md for the relation to the earlier pulsed result in [#361](https://github.com/OpenRSI-Foundation/physics-commons/issues/361).
