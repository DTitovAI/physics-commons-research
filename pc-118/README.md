# Sharp minimum downward variation of dark-energy density from finite BAO distances

Denis Titov (DTitovAI), 4 December 2026. Partial result for Physics Commons PC-118.

## Model and question

Consider a spatially flat FLRW history with \(H^2/H_*^2=m(z)+x(z)>0\). The known smooth function \(m\) describes the separately specified material background. The effective dark density \(x\) is in units of \(3H_*^2/(8\pi G)\), with \(H_*=100\) km s⁻¹ Mpc⁻¹. A true point anchor gives \(x(0)=(H_0/H_*)^2-m(0)\). The problem addressed here is how far, and how often in aggregate, every expansion history matching finite distance data must move down in \(x\) as redshift increases. This is relevant to late-time explanations of a high local expansion rate.

For \(0=z_0<\cdots<z_n\) suppose transverse distances \(D_M\) and radial distances \(D_H=c/H\) are given at the positive nodes. Set \(D_M(0)=0\). Compute an effective level \(e_i\) and a radial level \(r_i\) by

$$
\frac{H_*}{c}\left[D_M(z_i)-D_M(z_{i-1})\right]
=\int_{z_{i-1}}^{z_i}\frac{dz}{\sqrt{m(z)+e_i}},
\qquad
r_i=\left(\frac{c}{H_*D_H(z_i)}\right)^2-m(z_i).
$$

Assume each bin admits a finite \(e_i\) for which the radicand stays strictly positive throughout the closed bin. It is then unique. Assume \(m(z_i)+r_i>0\), including the anchor \(r_0=x(0)\). The same result holds with the extra condition \(x>0\) if every prescribed level is strictly positive. Positivity at the lower boundary of the admissible constant levels matters because the integral need not diverge there.

## Extremal interpolation theorem

Write \(s=(r_0,e_1,r_1,\ldots,e_n,r_n)\). For a smooth matching history let \(J=\sup_{u\le v}(x(u)-x(v))\) and \(V_-=\int_0^{z_n}[-x'(z)]_+dz\). Then

$$
\inf J=\max_{j\le k}(s_j-s_k),\qquad
\inf V_-=\sum_{j=0}^{2n-1}[s_j-s_{j+1}]_+ .
$$

A single sequence of smooth histories approaches both extrema while reproducing every radial value and every integral exactly. If the dark component is separately conserved, \(V_-\) integrates \(3[-(\rho_{\rm de}+p_{\rm de})]_+/[(1+z)\rho_*]\) in units with \(c=1\). It is a statement about this component. Total cosmic energy density also includes matter and radiation.

**Lower bounds.** In a bin, comparison of the strictly decreasing integrand with its constant-level value implies that a continuous matching history takes the value \(e_i\) at an interior point. If it lies on only one side then equality of integrals forces it to be constant throughout that bin. These points and the observed endpoints give the ordered list \(s\). Each decrease in that list contributes at least as much downward variation on its own disjoint time interval.

**Sharpness.** In each bin join the two endpoint values to a constant plateau \(k\) using monotone smooth transitions in boundary layers of width \(\epsilon\) times the bin length. Choose a smooth step flat to all orders at both ends. For \(k\) in a small closed neighbourhood of \(e_i\) the radicands have a uniform positive lower bound when the layers are short enough. This follows in the interior from \(m+e_i>0\), and near either endpoint from positivity for both ends of its transition. The integral is continuous and strictly decreasing in \(k\) and converges uniformly there to the constant-level integral. Values just below and just above \(e_i\) therefore bracket the measured integral for small \(\epsilon\). A unique \(k_i(\epsilon)\) matches it exactly and tends to \(e_i\). The bins glue smoothly. Their plateaus and endpoints, in order, give the exact two functionals for each approximant by monotonicity of every transition. Continuity in this finite list proves the two limits. An infimum allows plateaus and endpoint measurements that would require instantaneous transitions for exact equality.

## A one-sided test with the full published covariance

Let \(f=\min x\). For fixed sound horizon \(r_d\), every transverse, radial and volume distance in ruler units has a common componentwise upper envelope \(B(f)\). Evaluate the same observable in the constant history \(x=f\) to obtain it. Here \(D_V^3=zD_M^2D_H\). We use the envelope where \(m+f>0\). Equivalently one can test any specified positive equivalent rate \(h_\mathrm{eq}\) by imposing \(x\ge(h_\mathrm{eq}/H_*)^2-m(0)\). For any fixed nonnegative weights \(w\) normalized by \(w^\top Cw=1\), the Gaussian data vector \(Y\) then satisfies

$$
\Pr\!\left[w^\top\{Y-B(f_0)\}>\Phi^{-1}(1-\alpha)\right]\le\alpha
\quad\text{whenever }x(z)\ge f_0.
$$

The constant history at the tested floor attains equality in the Gaussian model. Inverting the statistic gives an upper confidence limit on the floor. For floors below the domain of the constant comparison the constraint is already satisfied in the direction of the reported upper limit. Downward excursion from any anchor is at least \(x(0)-\min x\). The same scalar Gaussian fluctuation gives simultaneous exclusion of shape parameters whose upper envelopes lie below the measured projection by more than the critical offset.

For a positive component, an anchor \(r_0\), total drawdown at most \(j\), and maximum rate of decline at most \(L\) impose \(x(z)\ge r_0-\min(j,Lz,r_0)\). This piecewise linear curve itself obeys both constraints in the nonnegative Lipschitz class. It maximizes every distance simultaneously. Positive smooth approximants give its upper envelope in the closure. For example, a smooth approximation from above is obtained by convoluting the Lipschitz decline with a causal smooth positive kernel of unit mass, extending the decline by zero before the origin, and scaling the decline slightly below one if necessary. The cap remains valid for curves that rise before they fall.

## DESI DR2 calculation

We used all 13 entries in the public Gaussian combined-tracer distance likelihood, including the isotropic point at \(z=0.295\), and its full 13-by-13 covariance. We fixed \(r_d=147.09\) Mpc, \(\omega_m=0.143\), \(\omega_r=0.0000418\) and \(m(z)=\omega_m(1+z)^3+\omega_r(1+z)^4\). These are an illustrative early-Universe calibration. The weights are proportional to \(C^{-1}[-B'(f_{\rm fid})]\) at an equivalent expansion rate of 70 km s⁻¹ Mpc⁻¹, independent of the observed distance vector. Every component is positive. The script gives the weights and release hashes. [DESI DR2 analysis](https://arxiv.org/abs/2503.14738) · [Versioned Gaussian likelihood](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2) · [Planck cosmological parameters](https://arxiv.org/abs/1807.06209)

| Quantity | Result |
| --- | --- |
| One-sided 95% upper ceiling on equivalent floor rate, hence on \(H_0\) for nondecreasing \(x\) | 69.3764 km s⁻¹ Mpc⁻¹ |
| 95% ceiling allowing arbitrary corruption of one fixed but unidentified redshift block | 69.5881 km s⁻¹ Mpc⁻¹ |
| 95% ceiling even if that block is selected after seeing the clean fluctuations | 69.8927 km s⁻¹ Mpc⁻¹ |
| One-sided 95% lower bound on drawdown with \(H_0=73.04\) fixed | 0.052176 in density units |
| One-sided 95% upper bound on \(r_d\) for nondecreasing \(x\), \(H_0=73.04\) and fixed material densities | 142.517 Mpc |
| Same calculation with \(H_0=67.4\) | 0 |
| Conservative ceiling uniform over \(145\le r_d\le149\) Mpc and \(0.140\le\omega_m\le0.146\) at the stated \(\omega_r\) | 71.4958 km s⁻¹ Mpc⁻¹ |
| Fixed \(H_0=73.04\), lower bound on \(\sup[-x']_+\) with the positive-component cap | 0.13186 per unit redshift |
| Same anchor, maximum decline rate limited to 0.5 per unit redshift | Drawdown at least 0.058283 |

The conservative ceiling uses the same weights and the smallest allowed \(r_d\) and \(\omega_m\). At fixed equivalent floor rate these maximize every distance because \(m(z)-m(0)\) increases with \(\omega_m\) for \(z>0\). Equivalently the drawdown bound with the fixed high anchor becomes 0.022319 across that box. The box is a sensitivity analysis and has no assigned probability content.

The sound-horizon limit is a second expression of the same scalar test. For nondecreasing \(x\) use \(f_0=x(0)\). Since all three distance ratios scale as \(1/r_d\), the upper limit is \(r_{d,\mathrm{ref}}\,w^\top B(f_0;r_{d,\mathrm{ref}})/(w^\top Y-\Phi^{-1}(1-\alpha))\) when the denominator is positive. This form makes explicit how a shorter ruler relaxes the conflict.

**Sensitivity to one biased redshift block.** Partition the 13 entries into the seven effective redshifts. Delete each group in turn, form new positive weights from the corresponding marginal covariance and the same fiducial derivative, then take the maximum of the seven upper limits. If a fixed unknown group is arbitrarily corrupted, at least the test omitting precisely that group has 95% coverage, hence the maximum does too. If the corrupted group can depend on the clean sample, compute all seven limits with tail size \(0.05/7\). With probability at least 95% all seven clean limits cover. Changing any one group, by any amount, leaves at least its own deletion statistic intact. The table gives both results. This protects against one-block corruption under the other stated likelihood assumptions. A common calibration bias across several redshifts requires a different model.

As a separate illustration, treating the published local \(73.04\pm1.04\) as a Gaussian measurement of the actual point value gives a one-sided 97.5% lower anchor of 71.0016. The BAO 97.5% ceiling is 69.4830. Bonferroni gives at least 95% joint coverage and a drawdown lower bound of 0.021334 for the fixed early calibration, without requiring independence of the errors. The actual ladder uses supernovae over a finite redshift range. Applying its compressed \(H_0\) to histories with arbitrarily fast local variation would require refitting those data. The BAO calculation likewise uses the published effective-redshift Gaussian likelihood. Extremely rapid evolution across a tracer window would require reanalysis at the survey level. These conditional bounds do not determine the cause of the Hubble discrepancy. [SH0ES measurement and methodology](https://arxiv.org/abs/2112.04510)

**Exact central-value illustration.** For the four lowest anisotropic nodes through \(z=1.321\), all levels are positive. The sharp extrema are \(J=0.254561\) and \(V_-=0.386869\) as infima. The next transverse difference gives \(e=-0.67646\), so an everywhere positive component cannot interpolate all six anisotropic central values exactly. Allowing a signed effective density with \(H^2>0\) gives full-data anisotropic infima 1.208954 and 1.737494. No statistical exclusion follows from interpolating noisy central values. The confidence analysis above includes all 13 observables with errors and covariance.

## Relation to earlier work and reproduction

Sen and Scherrer derived nonphantom bounds on the expansion history. Sahni, Shafieloo and Starobinsky used BAO diagnostics of dark-energy evolution. Liu and Zhao already used adjacent transverse BAO differences and radial nodes to estimate piecewise constant densities. Their analysis removes the absolute transverse offset and marginalizes nuisance parameters. This submission retains the anchored first interval, proves sharp extrema over arbitrary smooth interpolants, and tests the resulting floor and slope envelopes with the full Gaussian covariance. Keeley and Shafieloo tested late-time Hubble-tension solutions against multiple probes with a different inference procedure. [Sen and Scherrer](https://arxiv.org/abs/astro-ph/0703416) · [BAO diagnostics](https://arxiv.org/abs/1406.2209) · [Liu and Zhao](https://arxiv.org/abs/2604.06888) · [Keeley and Shafieloo](https://arxiv.org/abs/2206.08440)

Run **python verify.py** with NumPy and SciPy. It downloads the two small files from the pinned release and verifies their SHA-256 hashes. An offline copy can be supplied with **--data-dir DIRECTORY** using the release filenames. The output includes explicit smooth interpolants, an independent quadrature replay and 50,000 Gaussian boundary simulations. Results are reproduced in results.json. Physics Commons lists expert review for PC-118.
