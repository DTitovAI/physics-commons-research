# Six optical exceptional points and a strictly better regular one-photon measurement

Denis Titov, independent researcher. AI-assisted work. Physics Commons PC-1552.

## Result and scope

Consider the pulsed two-mode sensor specified below. Let $t=\tan(\theta/2)\in[0,1]$ tune the exchange angle, let $\eta$ be the fraction of the emitted light collected in each of two successive time bins, and let $F$ denote the accessible symmetric-logarithmic-derivative (SLD) quantum Fisher information at zero detuning, in units of inverse phase squared. The first-order field response of the repeated device has **exactly six** exceptional couplings in this range. All six are visible double poles. Each unfolds under the frequency shift being sensed.

**Theorem.** Supply exactly one probe photon in the two resonators, and one excited two-level pump atom per pass for two passes. Allow any input state on the one-photon subspace, including entanglement with an idle reference, and a joint measurement of the reference and collected light. For every $0<\eta\leq1$,

$$
\sup_{\substack{t\ \mathrm{exceptional}\\ \rho_{\mathrm{probe,ref}}}}
 F(t,\rho_{\mathrm{probe,ref}},\eta)
 \ \leq\ 0.511826\,\eta
 \ <\ 0.511835\,\eta
 \ <\ F(1/500, |0,1\rangle,\eta).
$$

The right-hand setting is regular and uses no reference. The separation is small. At perfect collection the first exceptional coupling already gives $0.511815475368$ with the photon in B, while the regular example gives $0.511836356054$ (rounded). The theorem locates neither the global optimum nor an optimal input at every exceptional point.

There is also a reversal of a pairwise comparison. Denote the fourth exceptional coupling in increasing order by $t_4$. At **every** positive efficiency, $t=13/25$ yields over 6.9 times the information at $t_4$ for a photon prepared in A. With the photon in B, $t_4$ yields over 5.5 times the information at $13/25$. These factors compare QFIs. A local standard-deviation bound scales as the inverse square root of QFI.

The scope is an engineered number-selective gain pulse with cross-saturation, two time bins, fixed port losses, and an exactly one-photon input without feedback. A coherent state of mean energy one, continuous lasing, equality of *absorbed* pump energy, matching the spectral linewidths as the coupler changes, or access to the residual resonators would define different experiments. This is a model-specific comparison for [the problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1552).

## 1. Device and resource accounting

Use boson modes A and B with annihilators $a,b$. Each pass has the following steps in order.

1. A fresh atom in $|e\rangle$ interacts with A. Write $|n,m\rangle$ for normalized photon states. The joint pulse sends $|n,m,e\rangle$ to
   $u_{nm}|n,m,e\rangle+v_{nm}|n+1,m,g\rangle$. The pairs $(u,v)$ are $(4/5,3/5)$ for $(0,0),(0,1)$, $(7/11,6\sqrt2/11)$ for $(1,0)$, and $(1,0)$ for $n+m\ge2$. Use the complementary real rotation on each paired ground-atom state and identity on unpaired states. The pulse is a unitary direct sum, conserving excitation. Equivalently it is generated in each addressed doublet by a Pauli $Y$ rotation with angle fixed by $(u,v)$. This specifies the engineering assumption, including inhibition by the total cavity population. Trace the outgoing atom without a measurement.
2. Apply the lossless exchange $\exp(\theta(b^\dagger a-a^\dagger b))$. Put $c=(1-t^2)/(1+t^2)$ and $s=2t/(1+t^2)$. The creation operators in the input polynomial are replaced by $c a^\dagger+s b^\dagger$ and $-s a^\dagger+c b^\dagger$.
3. Let B acquire the signal phase $\exp(i\phi b^\dagger b)$, with $\phi=\tau\delta$ for a signed angular frequency offset $\delta$ acting for a fixed dwell time $\tau$ per pass. Controls are ideal and detuning independent. The QFI for $\delta$ is $\tau^2 F$.
4. Mix B with a fresh vacuum port. The amplitude fractions retained and emitted are $3/5$ and $4/5$. Split the emitted bin again against vacuum with transmitted intensity $\eta$. Keep the transmitted bin and trace the missed light. The two retained time bins are distinguishable modes available jointly. Trace A and B after the second pass.

The pump has spontaneous emission probability $9/25$ from vacuum, stimulated emission probability $72/121$ with one A photon, and zero emission at total occupation two. It gives actual small-signal field gain. For a vacuum plus a weak A amplitude the output coherence multiplier for $\langle a\rangle$ is $(4/5)(7/11)+\sqrt2(3/5)(6\sqrt2/11)=64/55$. Atom flags are retained in the calculation until traced. The initial conditions and gain rule make $n+m\le2$ an exact invariant sector for all passes. No oscillator tail is discarded. The saturation rule operates in this experiment, since the second atom can encounter two stored photons.

The comparison changes only the exchange strength in a fixed time window and the stated input preparation. The signal dwell, tap, pump pulse, time, incident photon count and collection efficiency are fixed. The input has no coherence with other total photon numbers. The idle reference never traverses the sensor. There is no postselection.

## 2. Which couplings are exceptional?

The repeated one-pass channel sets the optical response. Its poles can be calibrated by an impulse train experiment. The sensing experiment uses only two passes. It does not infer the pole positions from two output samples.

Use the unnormalized basis $|n,m)=(a^\dagger)^n(b^\dagger)^m|0,0\rangle$ in the order $00,10,01,20,11,02$, with squared norms $w_i=n!m!$. The no-emission and emission atomic branches are $P_0=\mathrm{diag}(4/5,7/11,4/5,1,1,1)$ and $P_1$ with the only entries $10\gets00:3/5$, $20\gets10:6/11$, $11\gets01:3/5$. Let $U$ be the substitution of step 2. At zero shift the cavity amplitudes for atom flag $p$ and emitted count $j$ are

$$
K_{pj}=T_j UP_p,\qquad
T_j |n,m)=\binom mj(3/5)^{m-j}(4/5)^j |n,m-j).
$$

Terms with impossible occupations vanish. The outgoing mode is also in the monomial basis. Tracing it multiplies products of amplitudes by $j!$. In the basis $|i)(k|$, number difference $q=N_i-N_k$ is preserved. The channel block is

$$
(M_q)_{(u,v),(i,k)}=\sum_{p,j}j!\,(K_{pj})_{ui}(K_{pj})_{vk}.
$$

The dimensions for $q=0,1,2$ are $14,8,3$. Negative charges give conjugate blocks. A small field kick about a number-invariant state probes charge one and its conjugate. Write $M=M_1$. The response in this sector includes the effects of the mixed populations and of the two-photon coherences. Taking the two bare mean fields as a closed dynamics would miss these degrees of freedom.

### Exhaustive degeneracy count

Let $p(z)=\det(zI-M)$, suppressing $t$. Multiply every $K$ by $L=1375(1+t^2)^2$, so $\widetilde M=L^2 M$ has integer polynomial entries of degree at most eight. Its discriminant is

$$
D=\det\left[\mathrm{tr}\,\widetilde M^{i+j}\right]_{i,j=0}^7 .
$$

This is the square of the Vandermonde determinant by the trace power sums, valid also at coincident roots. The degree is at most $8\cdot 8\cdot 7=448$ by the determinant expansion. Changing $t$ to $-t$ conjugates the dynamics by the B parity, with a common sign $(-1)^j$ in each emitted branch that cancels in the channel. Thus $D$ is a polynomial of degree at most 224 in $y=t^2$.

The function **discriminant** in [verify.py](verify.py) reconstructs it using the 225 distinct squares of the integers from 0 to 224, with integer divided differences and fraction-free determinants. It checks another point and divides out $(1+y)^{164}$ and integer content exactly. The remaining degree is 60. Neither endpoint 0 nor 1 is a zero.

On each subinterval a Bernstein coefficient sign count bounds the number of interior roots including multiplicity. Indeed substituting $x=u/(1+u)$ in a degree-$d$ Bernstein expansion and multiplying by $(1+u)^d$ leaves its coefficient signs unchanged, so Descartes' rule applies. Subdivision at the midpoint uses integer sums with common positive scaling. All subdivision boundaries are checked. The total upper bound is six. Six disjoint sign changes in $t$ occur in
$(.005,.006),(.036,.037),(.137,.138),(.141,.142),(.5711,.5712),(.5714,.5715)$.
Consequently there is exactly one simple discriminant zero per interval. The program bisects them by exact integer sign tests.

A simple discriminant zero forces exactly one double eigenvalue. In fact the trace Hankel matrix has rank at most the number of distinct roots, and rank at most six would make the determinant derivative zero. There are seven distinct roots and the repeated root is real by conjugation. For a semisimple double root the two eigenvalue changes would each be $O(|\Delta t|)$ by restricting to its isolated analytic two-dimensional spectral subspace, where the unperturbed matrix is scalar. Their squared difference would then vanish to order at least two. Thus each double eigenvalue is defective.

### Visibility and unfolding

The program determines the repeated eigenvalue $z_*$ without taking a square root of the discriminant. Set $s_j=\mathrm{tr}\,M^j$. For the monic polynomial $Q(z)=z^7+\sum_{k=0}^6 q_k z^k$ of the distinct roots, solve $\sum_{k=0}^6 s_{i+k}q_k=-s_{i+7}$ for $0\le i<7$. The coefficient matrix factors as a square Vandermonde times the positive diagonal of multiplicities times its transpose. Then $z_*=s_1+q_6$. In increasing coupling order these poles, rounded, are

$$
0.493246519174,\quad 0.318955591137,\quad 0.225977191401,\quad
0.638075723131,\quad -0.302774691844,\quad -0.302769467312 .
$$

For stationarity the program checks that the characteristic polynomial of $M_0$ divided by $z-1$ and those of $M_1,M_2$ have all roots strictly inside the unit circle. Trace preservation supplies the exact unit root. The real Schur recursion normalizes to monic, checks $|c_d|<1$, then replaces $f(z)$ by $(f(z)-c_d z^d f(1/z))/z$. At each step this is the disk-stability test by Rouché's theorem (a unit-circle zero would persist). Finite-dimensional positivity and trace preservation give a stationary density matrix, unique by these tests. It is found by replacing the vacuum row in the fixed point equations by trace one.

Let $\Pi$ project to total occupation at most two. For a weak test kick generated by $\Pi(a^\dagger-a)\Pi$ in the exponent, the positive-charge input is $u=[\Pi a^\dagger\Pi,\rho]$. Write $\ell X=\mathrm{tr}(bX)$. The emitted mean field is $4/3$ times the returned B field, apart from the collection factor $\sqrt{\eta}$. The impulse transfer series with powers $z^{-n}$ starting at $n=1$ has numerator
$(4/3)\ell M\,\mathrm{adj}(zI-M)u$ over $p(z)$ before collection. The code encloses this numerator away from zero at every double pole, separately for the stationary state and for the two localized initial probes. This kick characterizes the device and is absent in the QFI runs.

With detuning, the charge-one block is $e^{i\phi B}M$, where $B$ is the diagonal of the B-occupation differences on the output operator indices. The common emitted photon number cancels. The code also excludes zero for

$$
\frac{\partial_\phi p(z_*)}{i}=-\mathrm{tr}\big(B M\,\mathrm{adj}(z_*I-M)\big).
$$

Since $p_{zz}(z_*)\ne0$, the two poles split at square-root order in the very parameter being measured. This does not determine the information of the emitted state.

## 3. Exact output and its information

Let $i$ label the incident photon location. For atom records $p,q$, emitted counts $j,k$ in that order, and final cavity state $f$, form the real path amplitude $v$ and its phase derivative divided by $i_{\rm imag}=\sqrt{-1}$, denoted $d$. With $m_h$ the B population in state $h$,

$$
(v,d)_{jk,i}^{pqf}
 =\sum_h (K_{qk})_{fh}(K_{pj})_{hi}
 \big(1,\,m_h+j+m_f+k\big).
$$

The sum inside the phase factor counts B occupation at the two sensing dwells. For detected counts $o=(a,b)$ and missed counts $(l,k')$, use $j=a+l$, $k=b+k'$. Multiply both amplitudes by

$$
\binom{j}{l}\binom{k}{k'}\sqrt{w_f\,l!\,k'!\,a!\,b!}\,
       \eta^{r/2} x^{m/2},\qquad
 r=a+b,\quad m=l+k',\quad x=1-\eta.
$$

This converts every outgoing mode to normalized coordinates. Denote the resulting arrays by $V,D$, with rows $(o,i)$ and columns $e=(p,q,f,l,k')$. For initial state $\sum_i |i\rangle|\psi_i\rangle$, insert $|\psi_i\rangle$ into the row sum for each $i$. The resulting output density and derivative are obtained by tracing the columns in the outer product of the amplitude and differentiating it. Equivalently the channel has unnormalized Choi blocks

$$
J=VV^T,\qquad \partial_\phi J=i_{\rm imag}G,\qquad
G=DV^T-VD^T.
$$

Everything is real at zero shift except the explicit factor $i_{\rm imag}$. For complex incident states use the conjugate bra on the reference. Each column has a definite collected total $r=1+p+q-N_f-l-k'$. The allowed output pairs in sectors $0,1,2,3$ are respectively $(00)$, $(01,10)$, $(02,11,20)$ and $(12,21)$. In particular this calculation retains coherence between the two bins. Measuring just the bin occupations can discard the first-order signal.

For any specified probe these finite formulas determine the local QFI. In a density eigenbasis with eigenvalues $\lambda_j$ it is
$2\sum_{\lambda_j+\lambda_k>0}|\dot\rho_{jk}|^2/(\lambda_j+\lambda_k)$, by solving $\rho L+L\rho=2\dot\rho$. A measurement in the local SLD basis attains the one-parameter information at the nominal point.

### Two localized input probes

For clarity, the rational calculation in **qfi** avoids diagonalizing a nearly singular density. For a photon in one port, in each sector strip off $\eta^r$ and the output factorial normalizations. Write the density and derivative as $\eta^r W^{1/2}R W^{1/2}$ and $i_{\rm imag}\eta^r W^{1/2}G_0 W^{1/2}$, where $W_{oo}=a!\,b!$. The remaining entries are polynomials in $x$. With $Y$ real skew, use $L=i_{\rm imag} W^{1/2}Y W^{1/2}$. Then

$$
R W Y + Y W R=2G_0,\qquad
F_r=2\eta^r\sum_{j<k} W_{jj}W_{kk}(G_0)_{jk}Y_{jk}.
$$

The vacuum contributes zero. For $r=1,2$ the certificate verifies positivity of the leading principal minors. For $r=3$ the only possible environment is two emitted pump quanta, empty final cavities and no missed photons. This is a rank-one block of size two with positive trace. Its skew equation is nonsingular even though the block has a zero eigenvalue. Cramer's rule gives $F/\eta=N(x)/Z(x)$ with $Z>0$. The computation checks this denominator sector by sector. It also certifies the derivatives with respect to $t$ by propagating first derivatives through the same polynomials.

At the six exceptional points the signs of $\partial_t F$ are $+,+,+,+,-,-$ for launch in A and all negative for launch in B. Thus none is even locally optimal for either fixed launch. For every efficiency, the regular A launch at $t=13/25$ beats every exceptional A launch by a factor greater than 1.01. The regular B launch at $1/500$ beats every exceptional B launch by a factor greater than 1.00003. The much larger reversed factors in the introduction involve just one specified pair.

## 4. A uniform upper bound even with a reference

The comparison of two fixed inputs leaves open the possibility of a better superposition or entangled input at an exceptional point. [reference.py](reference.py) rules that out relative to the regular B example.

**Tangent bound.** In the normalized arrays above one can use *any* real matrix $C$ of the same size as $V$ satisfying
$CV^T-VC^T=G$. For every one-photon input with an idle reference,

$$
F\ \le\ 4\lambda_{\max}\left(\mathrm{Tr}_{\rm bins} C C^T\right).
$$

Indeed, for a pure input let $\Psi$ be the vector of output, reference and environment obtained from $V$, and let $\Xi$ be the same contraction using $i_{\rm imag}C$. The assumed identity gives exactly the true reduced derivative after the environment trace. For the accessible SLD, $F=2\operatorname{Re}\langle\Xi|(L\otimes I)|\Psi\rangle\le 2\|\Xi\|\sqrt{F}$. The squared norm of $\Xi$ is bounded by the largest eigenvalue displayed above by contraction with the reduced input density. This reasoning needs no inverse of a singular output. Mixed probes are included by keeping a purification in the reference, or by applying the same inequality with the measurement extended by identity. This is a local channel-extension bound in the spirit of [Demkowicz-Dobrzański, Kołodyński and Guţă](https://arxiv.org/abs/1201.3940).

Here are the witnesses constructed by the code. Choose auxiliary matrices
$R_*=\left(\begin{smallmatrix}a&b\\ b&10000-a\end{smallmatrix}\right)/10000$
with $(a,b)=(1,50),(10,310),(200,1380),(200,1380),(6000,3500),(6000,3500)$ respectively. These fixed positive matrices help select a tight bound. They do not restrict the input state.

**Zero or one count.** In each of these sectors remove the factor $\eta^{r/2}$ from $V,D$ to give $\bar V,\bar D$. Write $J_r=\bar V\bar V^T$, $G_r=\bar D\bar V^T-\bar V\bar D^T$ and $W_*=I_{\rm bins}\otimes R_*$. In the vacuum sector $G_r(1)=0$ since at zero efficiency the channel always outputs vacuum and preserves trace for every input operator. Hence $G_0(x)$ in this paragraph is divisible by $1-x$. Put $b_0=\eta$, $b_1=1$. Solve for a real skew matrix $T_r$,

$$
T_r W_* J_r+J_r W_* T_r=G_r/b_r .
$$

Use $C_r=\eta^{r/2} b_r T_r W_*\bar V$. This gives the required tangent identically. In particular $C_0$ is of order $\eta$, so division of the final bound by $\eta$ is harmless. The skew systems have sizes one and six. Their determinants are proved strictly positive for $0\le x\le1$. The certificate computes their numerators by Cramer's rule. **little** returns the partial trace of $T_r W_*J_r W_*T_r^T$ as a numerator matrix and a scalar denominator.

**Two or three counts.** Group columns separately by $(r,m)=(2,0),(2,1),(3,0)$. Here use $C=D-VH$ with $H$ symmetric within each group, so its contributions to the skew identity cancel. For reproducibility the following rule picks the entries. Let $A_e,B_e$ be the amplitude and derivative columns with all square root factors in the detection formula removed, keeping the binomial coefficients. Put $w_e=w_f l!k'!$ and define $\langle A_e,A_j\rangle_*$ by summing over detected bins with weight $a!\,b!$ and contracting the two input components by $R_*$. Choose a real symmetric $h$ by solving the small linear equations

$$
\sum_k w_k\big(h_{ek}\langle A_k,A_j\rangle_*+
                      h_{jk}\langle A_k,A_e\rangle_*\big)
=\langle B_e,A_j\rangle_*+\langle B_j,A_e\rangle_*,\qquad e\le j .
$$

The code takes the midpoint of each computed interval and rounds it to a rational with 13 decimal places, using the same entry for both triangles. Put $H_{ke}=\sqrt{w_k w_e}\,h_{ke}$. Thus the stripped column becomes $B_e-\sum_k h_{ek}w_k A_k$. Only symmetry is needed for validity. The verified inequalities use the actual rounded values. The contribution to $\mathrm{Tr}_{\rm bins}(CC^T)/\eta$ has the factor $\eta^{r-1}x^m$.

**Comparison.** The file constructs the two-by-two slack matrix $uI-4\mathrm{Tr}_{\rm bins}(CC^T)/\eta$ after clearing the positive squared denominators. It proves strict positivity of its first diagonal entry and determinant for all $x\in[0,1]$ with $u=0.511826,0.5112,0.498,0.497,0.25,0.25$ at the respective exceptional points. Separately the exact SLD expression at the regular B setting gives $F/\eta>0.511835$. This completes the comparison. The uncollected limit $\eta=0$ itself gives zero information for all settings.

## 5. Verification details and relation to earlier work

Run **python3 -I verify.py** in this directory. The entry point loads the adjacent reference.py and needs only the Python standard library. The discriminant, interpolation and root counts are integer or rational. Each sign-change bracket is bisected 236 times. Other real enclosures use integers scaled by $10^{155}$ with outward rounding for products and reciprocals. Divisors must exclude zero. Displayed decimals are checked by rounding both endpoints. The reported residue exponents $k$ certify absolute values at least $10^k$ before the collection factor. For efficiency-dependent inequalities a polynomial of degree $d$ with power coefficients $a_j$ is converted to Bernstein coefficients multiplied by $d!$, namely $\sum_{j\le i}a_j\binom ij j!(d-j)!$. A positive lower endpoint for every coefficient suffices. Midpoint subdivision is applied when needed. The proof covers a continuum of efficiencies. [The optional check](crosscheck.py) uses normalized states, a spectral implementation of the exchange and a finite-difference derivative as a separate numerical check.

The comparison with prior work matters here. [Zhang et al.](https://arxiv.org/abs/1805.12001) treat quantum noise in linear EP systems. [Wiersig and Rotter](https://arxiv.org/abs/2603.10614) analyze coherent scattering and explain the role of decay rates and mode matching. [Darcie and Aitchison](https://arxiv.org/abs/2509.20346) analyze nonlinear fluctuations and signal-to-noise for coupled saturable resonators. Finite noise at an EP and the possibility that regular tuning wins are already known themes. The specific result here is an exhaustive pole count, an exact finite output calculation, and a uniform comparison even against reference-assisted one-photon probes in this saturating collision model. The shared-reservoir design in [Wang et al.](https://arxiv.org/abs/2611.22125) is different. No general prohibition on EP advantage follows.

Related Physics Commons discussion [#110](https://github.com/OpenRSI-Foundation/physics-commons/issues/110) and its [fixed-port comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/110#issuecomment-7372911077) concern passive coherent preparations and distinct measurement or matching conventions. [#118](https://github.com/OpenRSI-Foundation/physics-commons/issues/118) addresses reservoir memory in passive linear scattering. Here only the emitted light and optional reference are accessible, the pump input is finite and explicit, and the physical loss port is fixed rather than the pole linewidth.
