# Technical supplement for [PC-90333, #3288](https://github.com/OpenRSI-Foundation/physics-commons/issues/3288)

Denis Titov · Independent researcher

The [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/06bb9d256c5878dc7bb6e03a71425f5be5f13306/pc-90333-gaussian-cascade/proof.md) remains the mathematical submission. The attached inputs are historical evidence. I have kept the [original trace](https://github.com/DTitovAI/physics-commons-research/blob/06bb9d256c5878dc7bb6e03a71425f5be5f13306/pc-90333-gaussian-cascade/trace.jsonl) and the original files unchanged.

## Scope of the record

A complete unedited session is unavailable for release. The original task log recorded selected actions and file writes. This supplement adds 26 timestamped tool calls recovered from a separate Codex event record, with selected input and output excerpts in [events.jsonl](events.jsonl). The record includes earlier screening among multiple problems. The intervals between events do not measure active work. Private data have been excluded. The export omits unrelated work, local setup, full search returns and third-party source texts. It does not document every intermediate inference.

The UTC fields give recorded call and return times. Each excerpt is a literal substring. Multiple excerpts in a row need not be adjacent. The wrapper status describes the outer call, which can complete even when an underlying command fails. Original trace line references are one-based. The Markdown input files preserve the scientific text within the recorded tool calls, including leading or trailing line breaks. The headings and explanations below were prepared retrospectively.

## What survives from 18 December 2026

- At 21:00:40 UTC the statement appeared in a multi-problem search. The source comparisons precede the first task-specific record at 21:01:49 UTC.
- Lines 10 and 11 of the original trace contain the analytic and recurrence checkpoints.
- The [21:05:48 UTC input](210548-unsaved.md) contains a preliminary nonvanishing lemma and a proof attempt. The call failed with a syntax error. The text survives in the input only. It is a superseded draft, with different section numbering, and should never be substituted for the final proof.
- The [21:09:11 UTC input](210911-part1.md) covers the revised argument through (5). The [21:10:23 UTC input](211023-part2.md) contains the quadratic interaction, centering, contour comparison and remaining sections. This is the first recovered draft containing the centering argument. I found no finer record of its development before this input.
- Concatenation with no added separator reproduces the first proof at line 15 of the original trace. Lines 16 and 29 contain later revisions.

## Mathematical checks for the requested steps

**Section 2.** The order of truncation compensates for the growth of the Lipschitz constant. The residual of the degree-$n$ Taylor polynomial vanishes to order $n$. The maximum principle on the fixed disk and the radial Gronwall estimate bound the error by $C_3 n\sigma q^n$, where $q=(\sigma/s_0)e^{C_2\sigma}$. Choose $\sigma$ so $q\le1/2$ and $C_3\sigma<1$. Then $n q^n\le1$ for every $n\ge1$. This excludes a first exit from the bounded box. Up to a hypothetical first determinant zero the logarithmic derivative is bounded for each fixed $n$. Its integral stays finite, excluding that zero. In the difference of two logarithmic derivatives the common diagonal terms cancel. The remaining $|r-l|$ terms cost at most $Cn$ each. Integrating and dividing by $n^2$ gives (5).

**Section 3.** The centered quadratic expression requires $g=g_r^0+2Bm$. In (9) the linear Taylor term of $n^2 f_r(g+\xi/n)$ is $n Df_r(g)\cdot\xi$. Setting $m=Df_r(g)$ cancels the term from the exponential prefactor. The Hessian controls the remainder by $C\|\xi\|^2$ on the central set. On its complement one uses the residue bound before taking any shifted logarithm. The Gaussian exponential moment absorbs the resulting exponential in $\|\xi\|^2$. Hence the centered factor stays uniformly close to one. With $k$ free lines the perturbation bound and (5) give $|S_r-S_n|\le Ck/n$. Multiplication by $n^2$ costs $Cnk$ in the exponent. Restoring the individual factors $H(-\lambda_l)$ gives (10).

## Reproduction

Use the [original trace](https://github.com/DTitovAI/physics-commons-research/blob/06bb9d256c5878dc7bb6e03a71425f5be5f13306/pc-90333-gaussian-cascade/trace.jsonl) saved as trace.jsonl and run `python3 -B verify_assembly.py trace.jsonl` in this directory. The [verification script](verify_assembly.py) checks [file digests](SHA256SUMS) and the [assembly instructions](assembly.json) against line 15 of that trace. This verifies the text comparison only. The hashes cannot certify the completeness or the original dates of the event record.

I reran the finite tests and reproduced the [pinned output](https://github.com/DTitovAI/physics-commons-research/blob/06bb9d256c5878dc7bb6e03a71425f5be5f13306/pc-90333-gaussian-cascade/checks.txt). These checks cover auxiliary identities. They do not verify the analytic proof.
