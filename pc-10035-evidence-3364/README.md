# Technical supplement for [PC-10035, #3364](https://github.com/OpenRSI-Foundation/physics-commons/issues/3364)

Denis Titov · Independent researcher

The [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/36b44dc6c04b159abbe6dca8cb9a99eb79f6e30c/pc-10035-disk-trajectories/proof.md) remains the mathematical submission. The attached inputs are historical evidence. I have kept the [original trace](https://github.com/DTitovAI/physics-commons-research/blob/36b44dc6c04b159abbe6dca8cb9a99eb79f6e30c/pc-10035-disk-trajectories/trace.jsonl) and the original files unchanged.

## Scope of the record

A complete unedited session is unavailable for release. The original task log recorded selected actions and file writes. This supplement adds 21 timestamped tool calls recovered from a separate Codex event record, with selected input and output excerpts in [events.jsonl](events.jsonl). The record includes earlier screening among multiple problems. The intervals between events do not measure active work. Private data have been excluded. The export omits unrelated work, local setup, full search returns and third-party source texts. It does not document every intermediate inference.

The UTC fields give recorded call and return times. Each excerpt is a literal substring. Multiple excerpts in a row need not be adjacent. The wrapper status describes the outer call, which can complete even when an underlying command fails. Original trace line references are one-based. The Markdown input files preserve the scientific text within the recorded tool calls, including leading or trailing line breaks. The headings and explanations below were prepared retrospectively.

## What survives and what is missing

The problem appeared in an earlier scan on 18 December 2026 at 21:31:27 UTC. The focused scan on 19 December includes the statement at 01:55:14 UTC and a literature search at 01:55:21 UTC. The original task trace starts at 01:56:07 UTC. An attempted search display at 01:58:42 UTC failed. The original trace records the source comparison and weighted coordinate identity in lines 6–7 at 01:59:28 UTC.

The [02:00:52 UTC input](020052-input.md) already contains the whole proof. Removing one initial line feed gives exactly the text at line 8 of the original trace. I found no earlier separately written drafts of §§1, 2, 4 or 5 in the examined events. The missing detail is how those arguments developed before this single write. The task log did not capture that progression. I have no evidence that any draft file was deleted. The jet reconstruction note at 02:01:46 UTC and the unsuccessful and corrected tests in lines 10–13 came later. They cannot establish the missing earlier sequence.

## Mathematical checks for the requested sections

**Fixed orders and imaginary time.** In §1 the determinant, transported curl and boundary identities determine each coefficient by a linear div–curl problem. At order $n$ the nonlinear data have total degree $n$ in the initial vorticity. The estimates and passage to the limit need only finitely many derivatives at a time. In §2 the logarithmic term makes the angular speed of size $|\log s|$ while the logarithmic radial derivative remains bounded. At the first crossing $P$ tends to zero with nonzero derivative and $Q$ tends to a positive value. The term $-F'(P)P'$ makes $Q''$ unbounded. This gives radii tending to zero for different diagonal labels. Each of those individual germs still has a positive radius.

**From those radii to fixed labels.** The disk automorphism with weighted vorticity in §3 makes the order-$n$ pulled trajectory coefficient a polynomial of degree at most $4n$ in the parameter. In §4 a positive-measure set of radii with a common exponential bound would give parameter sets of uniformly positive measure. Interpolation back to zero multiplies the bound by at most $(2e/\ell)^{4n}$, still exponential. Smooth approximation would then give a common positive lower radius for the diagonal germs, contradicting §2. In §5 an interior ball of data satisfying the bound at one nonexceptional label would, by interpolation along affine lines, bound every leading coefficient on smooth unit directions. That would put the radius in an exceptional set. Baire's theorem applies for each fixed nonexceptional label. The resulting dense set of data may depend on that label.

## Reproduction

Use the [original trace](https://github.com/DTitovAI/physics-commons-research/blob/36b44dc6c04b159abbe6dca8cb9a99eb79f6e30c/pc-10035-disk-trajectories/trace.jsonl) saved as trace.jsonl and run `python3 -B verify_assembly.py trace.jsonl` in this directory. The [verification script](verify_assembly.py) checks [file digests](SHA256SUMS) and the [assembly instructions](assembly.json) against line 8 of that trace. This verifies the text comparison only. The hashes cannot certify the completeness or the original dates of the event record.

I reran the finite tests and reproduced the [pinned output](https://github.com/DTitovAI/physics-commons-research/blob/36b44dc6c04b159abbe6dca8cb9a99eb79f6e30c/pc-10035-disk-trajectories/checks.txt). These checks cover auxiliary identities. They do not verify the analytic proof.
