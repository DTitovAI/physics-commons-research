# PC-91745 · Uniform small-mass ball entropy bound for all coherent Cauchy data, part (b)

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

For the free scalar in $3+1$ dimensions and any ball of radius $R$, I obtain $S_m(\phi,\pi)\le(1+C(mR)^2\log(e/(mR)))S_0(\phi,\pi)$ for $0<mR\le1$ with an absolute constant, holding the original Cauchy data fixed. A radial integral intertwines the equations and controls the cost in massless entropy. On central time tests I split the inverse covariance integral, compare successive angular weights at low parameter, and estimate a frequency translation after integration on the tail. The constants are uniform up to the spatial boundary and in angular momentum.

Submitted for expert review. The proof uses fixed Cauchy data. It neither computes an optimal constant nor proves an asymptotic equality.

Run `python3 -I -B check.py` from this directory with the Python standard library, assertions enabled. The script tests 1,920 radial coefficients, 108 half-density identities and 35 quadratures of the integrated inverse at positive, zero and negative frequencies. These tests do not prove the continuum estimates. The general argument is in the proof. No official checker verdict or independent validation is claimed.

[PC-91745 · Mass dependence of wave-packet entropy in a ball](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91745) · [Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/20426) · [Longo and Morsella](https://arxiv.org/abs/2012.00565) · [Bostelmann, Cadamuro and Del Vecchio, Lemma A.1](https://arxiv.org/abs/2012.14401) · [Bostelmann, Cadamuro and Minz](https://arxiv.org/abs/2209.04681)

[Checksums](SHA256SUMS) cover the other files. Text and data CC BY 4.0. Code Apache-2.0.
