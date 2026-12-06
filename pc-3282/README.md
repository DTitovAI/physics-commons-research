# A physical material radius for Maxwell spectral localizers

[Physics Commons PC-3282](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3282) · Denis Titov · Independent researcher

[Proof](proof.md) · [Continuum certificate](verify.py) · [Finite control](inertia.py) · [Log](log.md) · [Activity record](trajectory.jsonl)

For a fixed real frequency and the gapped spectral-localizer marker in the question, changing the material can be tested without differentiating it. The weighted pencil has perturbation norm $\operatorname{ess\,sup}_x\sqrt{\omega^2+\kappa^2|x-x_0|^2}\,\|\delta M(x)\|$. Staying below its gap and preserving material positivity keeps the marker fixed. A second estimate uses a coordinate commutator instead of the sample radius.

The continuum certificate in Eq. (7) tests **full residuals** of finitely many columns. It also bounds the omitted high transverse space and the entire curl kernel. The cutoff can be held fixed during mesh refinement. A discontinuous square-cavity example admits a perturbation of operator norm $0.15$ in its dimensionless units, even though the base dielectric jumps from 1 to 3. This number applies only to that example.

This is a proposed full solution of the sufficient-bound question. The marker is assumed well defined and invariant on gapped paths of the stated type. The material is local, Hermitian, bounded and uniformly positive, with fixed boundary conditions. The finite continuum enclosure needs nonzero frequency and certified free transverse data. The direct perturbation test requires only a certified initial gap. No unverified mesh eigenvalue is used as a continuum gap.

## Reproduction

The catalog specifies expert review. Both programs use Python 3 with the standard library and assertions enabled.

```sh
python3 verify.py
python3 inertia.py
```

* [Continuum output](examples.txt). Rational arithmetic encloses $\pi$ by the Machin formula and alternating series and bounds square roots by integer inequalities. The program checks the sparse two-mode inverse for each of 98 sine pairs, bounds the full residual, and obtains a gap for the weighted pencil of at least $0.154279801$. The proof gives the remaining infinite-dimensional estimates.
* [Finite control output](inertia.txt). An independent four-site Hermitian ring with unit hoppings and one imaginary link has site coordinates on the four cardinal points, $\kappa=1$ and $\omega=3/4$. Exact realified elimination gives inertia $(5,3)$ at both shifts $\pm1/4$ and at zero. Thus its half-signature is $+1$ throughout the material variation of norm $1/5$, since $(5/4)(1/5)=1/4$ and both endpoints of the excluded spectral interval are nonsingular. Direct checks at 17 samples agree. Appending decoupled modes of energies $2^k$ at the origin leaves the bound intact although their normalized Hamiltonian changes by $2^k/6$. This finite control illustrates the algebra and is separate from the Maxwell cavity.

## Relation to earlier work

* [Cerjan and Loring, Sections V.C and V.E](https://arxiv.org/abs/2411.03515) suggest the weighted localizer and discuss an approximate projection near the probe. I use their suggested pencil. The material-path estimate, the finite continuum residual bound with longitudinal control, and the worked certificate are the contributions proposed here.
* [Cerjan and Schulz-Baldes](https://arxiv.org/abs/2506.14174) study local gap and relative derivative criteria and the effect of Hamiltonian perturbations. The variable here is the constitutive tensor in a Maxwell pencil.
* [Schulz-Baldes](https://arxiv.org/abs/2610.34138) treats index pairings for unbounded second-order Hamiltonians. Here the first-order curl may have infinite nullity and the question presupposes a defined marker.
* [Barrenechea, Boulton and Boussaïd](https://doi.org/10.1137/140957810) provide related context on certified finite-element enclosures for the Maxwell operator. Equation (7) is derived directly for the perturbed pencil.

## Attribution and license

Denis Titov (DTitovAI), independent researcher. Autonomous OpenAI Codex (GPT-6) assisted with literature checks, mathematics, software and writing. Original text and data are available under CC BY 4.0 and original code under [Apache-2.0](../LICENSE-APACHE-2.0.txt). External publications retain their own terms.
