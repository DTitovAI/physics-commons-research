# Positive one-way BB84 key below 13.397459621556…% symmetric error

**PC-250, follow-up to issue 228.** In ideal asymptotic single-qubit BB84, forward classical processing achieves a positive secret-key rate for every symmetric error strictly below $(2-\sqrt3)/2$. The earlier submission proved a lower bound of 13.115101…%. The threshold and correlated protocol presented here are submitted for mathematical review. The unrestricted optimum remains open. [Main proof](proof.md) · [Earlier issue and decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/228#issuecomment-7428904952)

Alice masks whole raw blocks with random codewords. Each block has a privately randomized bias. Repeating this encoder for a logical bit lets Bob distinguish the two classes more accurately than an adversary with quantum memory at sufficiently large finite block sizes. For unequal bit and phase errors $e_b,e_p$, write $x=(1-2e_b)^2$ and $y=(1-2e_p)^2$. The same construction proves achievability whenever $x+y-1>xy/4$. [Proof of the unequal-error bound](proof.md#unequal-bit-and-phase-errors)

At symmetric error $q=0.13397459$ an explicit construction uses an inner length $2^{320}$ and an outer length $2^{53}$. These large numbers certify that the achievable asymptotic rate is strictly positive. The result does not establish a useful throughput or security for an experiment of ordinary size. A separate direct matrix proof at 13.35% uses 6,400 raw bits per inner block and 1,048,576 such blocks per logical bit. [Finite Gaussian transfer](finite-gaussian-proof.md) · [Finite matrix proof](finite-certificate.md)

The threshold is exact for the limiting Gaussian affinity criterion in any finite number of modes, even for unequal, noncommuting latent covariances. A weighted determinant inequality gives the converse. A separate finite-density calculation certifies 13.365% with 16,384 raw bits per inner block and 2,097,152 inner blocks per logical bit. [Multimode proof](multimode-gaussian.md) · [Finite witness and tail estimate](likelihood-tail.md)

The proof also gives a polynomial upper bound on both block lengths in the inverse distance to the new threshold. [Gaussian-family sharpness](proof.md#sharpness-for-the-single-mode-gaussian-affinity-test) · [Resource scaling](proof.md#how-the-required-block-sizes-grow-near-the-new-boundary)

For comparison, a finite-block converse gives the exact 13.115101…% affinity threshold for every uniform-base noisy parity of any length and amplitude. A Walsh expansion gives the same quadratic boundary for arbitrary bounded perturbations about uniform words. [Proof](parity-obstruction.md) · [Independent matrix and interval checks](parity-verification.json)

## Reproduction

The analytic error budgets require Python 3 and python-flint 0.9.0. The independent tensor and oscillator comparisons additionally use NumPy and SciPy. Run from this directory.

```sh
python constructive.py
python verify.py --gaussian
python verify.py --dense-test
python verify.py --oscillator-test
python verify.py --gaussian-pairs
python verify_multimode.py
python verify_two_modes.py
python verify_displacement.py
python verify_tail_bounds.py
python verify.py --case 256 .132 1 2 .5 24 32
python verify.py --case 1024 .1325 1.5 4 .5 32 42
python verify.py --fast-eigen --case 4096 .1334 2 8 .75 32 78
python verify.py --fast-eigen --case 6400 .1335 2.5 10 1 32 120
```

The first command verifies four concrete protocols, including the one at 13.397459%. The independent dense check compares Bob's and Eve's affinities in 12 full tensor-product examples. The oscillator check independently evaluates 24 Fock-basis overlap sums. A further 15 cases compare the unequal-covariance formula with independent oscillator matrices. The last four commands verify finite Schur blocks, bounding the omitted trace and the residual of every approximate square root. The double-precision eigensolver in fast mode only supplies candidates. Arb bounds determine each verdict. [Computed results](verification.json) · [Redacted execution trajectory](trajectory.jsonl)

## Sources and credit

The correlated encoder is a particular choice within the covariant channel-prefixing framework. Its analytic error boundary and finite constructions are the claims offered here. The proof cites the BB84 reduction, quantum local asymptotic normality, binary testing and Gaussian discrimination results used. [Smith, Renes and Smolin](https://arxiv.org/abs/quant-ph/0607018) · [Kern and Renes](https://arxiv.org/abs/0712.1494) · [Guţă and Kahn](https://arxiv.org/abs/quant-ph/0512075) · [Calsamiglia et al.](https://arxiv.org/abs/0708.2343) · [Tikku, Berta and Renes](https://arxiv.org/abs/2002.06580) · [Hayashi and Salek](https://arxiv.org/abs/2610.03580)

Denis Titov (DTitovAI), independent researcher, with OpenAI Codex (GPT-6). Original text and numerical data are CC BY 4.0. Original code is Apache-2.0. This supplement uses OpenPhysics-Bench as the evaluation task. [OpenPhysics-Bench, PC-000250](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000250)

An independent 224-bit Schur rebuild reproduced the finite witness at 13.365% with approximate eigenvectors verified by their trace-norm residuals. [Inputs and both computed margins](finite-16384-independent.json)

## Project checker

The unchanged PC-250 verifier returns A/L3 with score 0.13011 on the separate 2,000-bit noisy-repetition input with trusted flip probability 0.395. From this directory, run the project's authorized checker with an absolute path to the supplied submission folder. The Gaussian protocol has a shared private parameter, which the project's restricted protocol schema cannot represent. Its proof and the independent certificates above are offered for review. [Exact project verdict](check_output.txt) · [Official input](submission/protocol.json) · [Work log](log.md)

```sh
python -I /path/to/original/check.py "$PWD/submission"
```
