# PC-90613 · Transmission eigenvalues accumulate at the cloak pole in every fixed angular channel

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090613/) · [Proof](proof.md) · [Internal review](review.md)

All fixed admissible parameters in dimensions two and three. This is the finite accumulation question in Conjecture 3.2 of Cakoni, Hovsepyan and Vogelius after the change of variables to (4.1).

For every fixed harmonic degree $\ell$, there are distinct transmission eigenvalues for all sufficiently large $n$ with
$$
k_{n,\ell}=\kappa+\frac{\kappa^2 L^2}{D'(\kappa)\pi^2(n+1/2)^2}+O_\ell(n^{-4}),
\qquad L=\int_\varepsilon^2\sqrt{J_d(r)}\,dr .
$$
The radial channel alone suffices. In addition, for suitable positive constants at least $cN^{3/2}$ distinct frequencies lie in $c_1/N^2\le |k-\kappa|\le c_2/N^2$ for every sufficiently large integer $N$.

Use $D(k)/k^2=z^{-2}$ near the pole. The regular ball solution has a holomorphic logarithmic derivative at the matching sphere. In the shell a change to optical length gives a cosine determinant with a uniformly small error. Rouché's theorem locates one zero per large radial layer. Tracking the bulk and boundary phase shifts separately resolves the growing angular window.

[Problem proposed by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4771). The proposal supplies the question. No earlier solution submission to this problem was used.

[Cakoni, Hovsepyan and Vogelius, Conjecture 3.2 and §4](https://arxiv.org/pdf/2304.09461#page=7) · [Engström and Torshage](https://arxiv.org/abs/1709.01462) · [Hovsepyan](https://arxiv.org/abs/2304.09470) · [Cakoni et al.](https://arxiv.org/abs/2401.00998)

## Reproduction

Use Python 3 with assertions enabled in this directory.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

An internal Green-function argument independently recovers accumulation at fixed degree. Direct floating-point shooting in the original radial equation gave 18 consistent sample checks, with no numerical premise in the proof.

The tests are supplementary. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
