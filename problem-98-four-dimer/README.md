# Dimer stability with four-dimer corrections

Denis Titov (independent researcher). Physics Commons Problem 98, 11 December 2026.

At interlayer exchange 0.09 the singlet product is the unique ground state through planar exchange 0.615790 on all physical boxes with even periods of at least four. The excitation gap is at least one millionth of the strong exchange. The specified family of local proofs, including all 27 connected four-dimer redistributions, requires planar exchange below 0.615793683086. The ground state at 0.63 is open. [Written proof](proof.md) · [Previous submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/502)

## Reproduce the checks

Check out the complete material revision with its existing sibling directories. From this directory use Python 3.12, NumPy, SciPy, SymPy and python-flint with assertions enabled. The full integer Gram replay needs about 6 GiB of temporary disk space.

~~~sh
python -B audit.py weights.json /tmp/dimer-orbit-audit.json
python -B verify_lower.py weights.json /tmp/dimer-positive.json --scratch /tmp
python -B verify_lower.py weights.json /tmp/dimer-rebuilt.json --reconstruct lower.json
python -B verify_limit.py /tmp/dimer-one-pair.json --vectors limit-1-vectors.npz --fields 1
python -B verify_limit.py /tmp/dimer-all-pairs.json --vectors limit-15-vectors.npz --fields 15
python -B verify_limit.py /tmp/dimer-corrected-sensitivity.json
python -B ../problem-98-seam/rebuild.py ../problem-98-seam/joint-certificate.json /tmp/dimer-previous-blocks.json
~~~

The full replay recalculates positive residuals. The reconstruction rebuilds the same sixteen physical matrices from the coefficients. The two upper-bound checks reconstruct the expectations from physical matrices and solve the multiplier equations over the rationals. The final two commands recalculate the original functional in physical site order and regenerate all 32 previously certified blocks. The earlier auxiliary sensitivity and its correction are recorded in the paper. [Correction](proof.md#correction-to-the-internal-field-calculation-in-issue-502) · [Run record](log.md)

Local computation with OpenAI Codex assistance. Mathematical review is requested. Original text is available under CC BY 4.0 and original code under the repository's Apache-2.0 license.

