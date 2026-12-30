# PC-91449 · The critical step-return function at a slow exclusion bond

Denis Titov · proposed full solution

For $g=\Gamma_c$ my proposed limit is
$$
 N^{-1/2-2g^2/\pi} Z_N(g+\xi/\sqrt N)
 \longrightarrow \frac{C_*}{g}\int_0^\infty
                  \exp(\xi r/g^2-B r^2)\,dr .
$$
Here $C_*$ is the unrestricted constant of Zhang and Cui and (1) gives $B>0$ by two heat profiles of the normalized principal eigenfunction of the time kernel.

Mixed exact and Gaussian evolution at a time cut reduces the exclusion loss to a scalar quadratic term, and analytic continuation gives the entire window.

The analytical answer is an integral with specified operators and convergent coefficients. Numerical mesh values are diagnostics only.

[Proposal #14122](https://github.com/OpenRSI-Foundation/physics-commons/issues/14122) by Xinglang Zhang and Zhiqing Cui establishes the comparison, critical bounds and normal family argument in [their accompanying analysis, §§2–7](https://github.com/DelicateNorman/slow-bond-return/blob/6f7334c61247bdbf09197b13521386069b4d1bb8/proof.pdf). I use those ingredients to identify the loss from exclusion and the common limit.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

The script checks the exclusion polynomial, excess, transport and dissipation on finite sets with rational arithmetic, followed by floating-point diagnostics for two cut identities. The numerical lines may vary in their last digits. The script does not certify the limit. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
