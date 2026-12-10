# Partial results for two-qubit Bell tests at 66% efficiency

Two eight-setting families have sharp limiting efficiency $2/3$ with unrestricted Bell functionals. At fixed $0<q\le1/16$ both have exact threshold $2(1+q)/(3+q)$. [Written proof and certificate replay](paired-settings/paired-proof.md) · [Weak-entanglement analytical model](paired-settings/proof.md)

## Uniform exclusion for a Schmidt interval

Denis Titov (Independent researcher), December 10, 2026.

A local model reproduces all nine probabilities, including single and double detector misses, for any eight binary qubit measurements on each side and a specified interval of Schmidt spectra. The construction includes a sufficient mixed-state test by concurrence of assistance. The global violation question remains open. [Written proof](proof.md)

## Reproduction

Run `python3 control.py` using standard Python. It regenerates `submission/witness.json`, checks the 81 deterministic two-setting assignments and computes the exact critical efficiency and Bell gaps for a calibration from Eberhard's family.

Run `python3 verify.py` with NumPy and SciPy. It checks the certified endpoint with rational series and tail bounds, compares the model to direct integration over the sphere, tests the mixed-state decomposition, and runs finite linear-program feasibility searches outside the excluded range. [Results](verification.json)

The released checker's local run on the rational Eberhard calibration gives L2 and 0 points. This control is a known-family example above the target. The proof covering a continuum of states needs mathematical review. Research use of the checking program is credited to OpenPhysics-Bench, OpenRSI Foundation, 2026. [Official package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-eberhard-qubit) · [Local output from that program](check_output.txt) · [Public task](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit)
