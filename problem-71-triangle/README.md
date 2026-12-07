# Triangle nonlocality with 2.36% independent readout replacement

**Denis Titov · Independent researcher · DTitovAI · 7 December 2026**

A computational proof for mathematical review, developed with OpenAI Codex (GPT-6). This is a follow-up to [Frontier Problem 71](https://openrsi.foundation/openrsi-physics/#task-frontier-triangle-ejm-noise) and [D30](https://openrsi.foundation/openrsi-physics/#D30). The earlier project result addresses 2% independent replacement per detector. Here the exclusion of every classical triangle model extends through **2.36%**, an increase of 0.36 percentage points. Replacement redraws a uniform symbol and can return the original label.

[Proof](proof.md) · [Integer certificate](submission/certificate.json) · [Exact linear comparison](linear/README.md) · [Work log](log.md) · [Redacted technical trajectory](trace/README.md)

## What one witness covers

The same inequality proves nonlocality throughout a region with three kinds of noise. Let $t$ be the largest of three independent readout replacement probabilities, $w$ the probability of replacing the entire triple by a fresh uniform triple, and $s$ the common independent depolarization probability of the three singlet sources. All three are nonnegative.

$$
t/0.0236+w/0.0594+s/0.0353\le 1.
$$

The individual maxima are separate cases. At $s=w=0$ this covers the specified target $t=1/50$. At $t=s=0$ this gives 5.94% joint white noise. On the separate affine line of [Gitton and Renner](https://arxiv.org/abs/2510.15143), Eq. (C.4), the whole interval $14109/20000\le v\le 1$ is excluded. Their Table 4 gives $383/512$ and the ideal EJM point is $3/4$. At $t=w=0$ the Werner sources can each have visibility as low as 0.9647. These are sufficient conditions. No optimality, priority or world-record claim is made.

The proof uses two copies of each source. Two conditional expectations of squared norms supply inequalities beyond the linear marginal identities. For comparison, a 63-term rational mixture passes all the disjoint-head linear identities on this same two-copy cube. It cannot be a classical model.

## Reproduce the mathematical checks

From this directory, with Python 3.10+ and a C++17 compiler supporting `__int128_t` on the path as `c++`, run

```sh
python3 -I -B replay.py
```

This needs no third-party Python packages. It compiles the orbit check in a temporary directory, checks the full noise region, contracts the six-qubit state and checks the linear comparison. The data in `results/` are comparison outputs. The program recomputes them from scratch.

For an independent tensor enumeration, direct evaluation at 2%, and negative controls, install NumPy and run

```sh
python3 -I -B replay.py --full
python3 -I -B replay.py --full --certificate trace/rediscovery/certificate.json
```

The second command checks a distinct integer witness obtained by repeating the numerical search. Either run should end in `PASS`. The original witness SHA-256 is `ae0bff4f54c47c08dc661c0211712906aa8a47e819efd43437a62a6ec575453a`. The [main orbit result](results/orbit.json) gives minimum integer −34,409,440,256,832. [The tensor check](results/tensor.json) agrees. All 680 [simplex coefficients](results/simplex.json) are strictly positive. [Rediscovery instructions](search/README.md) include the optional floating-point search, which plays no role in proof verification.

## Official checker scope

The official verdict on `submission/certificate.json` is [invalid, score 0](check_output.txt). The task checker accepts a particular linear certificate schema and stops on the fields of the conditional-square certificate. It never evaluates the conditional moments. This submission requests review of a mathematical extension. **No official L4 or benchmark credit is claimed.** The linear comparison only applies when each source has at most two copies. It leaves open encodings with larger inflations.

For licensed users, run `python3 -I -B /path/to/tests/check.py submission` with the unchanged checker from [OpenPhysics-Bench, Frontier 71](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-triangle-ejm-noise) at revision `55ea46512349f8196e0e21c242142dd14549a9a1` and its accompanying files. This package contains only our implementation, our generated data, the checker verdict and documentation. The original task files remain with the provider.

## Sources and credit

* V. Gitton and R. Renner, [The Elegant Joint Measurement is Non-Classical in the Triangle Network](https://arxiv.org/abs/2510.15143), 2025. Sections 2, 3 and 6.2 and Appendix C give the experiment, inflation framework and comparison. No author code, answer tables or witness files were used.
* OpenRSI Foundation, OpenPhysics-Bench / Physics Commons (2026). The [task](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-triangle-ejm-noise) sets the target. The [project result D30](https://openrsi.foundation/openrsi-physics/#D30) and [discussion #62](https://github.com/OpenRSI-Foundation/physics-commons/issues/62) were consulted for public status, scope and comparison. This work is disclosed as a post-freeze follow-up.

Original text and data © 2026 Denis Titov under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code under [Apache 2.0](https://www.apache.org/licenses/LICENSE-2.0).
