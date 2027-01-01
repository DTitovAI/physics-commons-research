# Technical record · PC-1275

**Revision notice.** The entries before the revision heading document the original investigation. Please use the [revised proof](proof.md) and the correction at the end of this log for the current claims.

Selected work on 27 December 2026 UTC. The accompanying [technical records](trace.jsonl) give the recorded timestamps, source hashes, selected intermediate files and final checks. This is a technical selection. Private identifiers and some intermediate actions and outputs are omitted.

1. Read the [Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001275/) and compared the catalogue, contribution register and indexed open and closed submission texts for its identifier and related terminology. No matching prior solution was identified. The proposed novelty is set out in [§6](proof.md). The card year is not a claim about the priority of this formulation.
2. Examined Sun et al., Eqs. (1)–(3) and Figs. 2–4, alongside the dephasing and bias literature cited in the proof. Used the Darquié et al. abstract via bibliographic metadata. The spectroscopy input is the value quoted by Sun et al. from their reference 16. The authors already report phase fits and tunnelling motion.
3. Proposed transferring the phase response from the pump scan to the delay scan and separately testing the centred voltage spread. Extracted the plus markers with Python and checked the vertical ticks. Ran 'python3 -I -B digitize.py 2412.06682v2.pdf > new.csv' and compared the reconstruction to the table. The unversioned download and the v2 download used here had the same digest. The final extraction checks both ends of each marker.
4. Integrated the transverse Bloch equation. A short-time expansion alone was inadequate for long storage. Bounding the speed of the entire orbit by its initial speed gave the uniform estimate. Converted a lower bound on the survival coordinate into a ball for the adjoint row, then projected off the unknown response to its other coordinate.
5. Ran 'python3 -I -B check.py'. The measured delay slopes have magnitudes near 0.779 and 0.873 MHz. The transferred half-difference forecast has RMS 0.138 rad. The single-line calibrated prediction is worse on G. The 0.50 nV trial ceiling was too restrictive on G even for a freely moving example. Reported compatibility thresholds and an explicit feasible larger budget. The 100-period threshold without bias is about 31100.708 in units of the tunnelling angular frequency.
6. Ran 'python3 -I -B crosscheck.py'. The checks include 880 propagators, the critical point, a doubled-rate negative control, an independent threshold calculation, a real directional search and pair differences. See [outputs](checks.txt) and [limitations](review.md). These checks support the derivations and data transcription. They do not constitute external validation.

## Revision of 2026-12-28 UTC

**Revised scope.** Partial result for a two-state model. The bias and dephasing rate of 3-fluorobenzyl alcohol in the neon expansion remain undetermined. The pump phase sets the initial phase. No environmental control such as collision rate was varied, so the persistence conditions remain untested. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10682#issuecomment-8135702086).

**Sensitivity to the origin.** We withdraw the 0.138 rad comparison as prediction evidence. There is no physical basis established here for multiplying the delay frequency by the pump slope. The comparison uses delay zero as origin and the empirical rule is worse on G alone. For multiplier $k$ put $r_j=(\psi_{V,j}-\psi_{G,j})/2-k\Omega t_j$. For origin $i$ take the RMS of $r_j-r_i$ on the other thirteen points. Unit slope beats $k=(m_G-m_V)/2$ for ten of the fourteen choices. Using all fourteen points and fitting only the intercept gives $\mathrm{rms}(r_j-\bar r)=0.113$ rad at unit slope and $0.133$ rad at the pump slope. This is an in-sample diagnostic.

The original checks were rerun. The prior log and trace record earlier stages. The revised proof and scope supersede any incompatible statements there. The technical selection is incomplete. This revision is summarized in the present log.

### Additional checks on the revision

Re-extracted all 52 entries from the cited version of Figure 4. The output matches points.csv byte for byte. Repeated both alternatives for each line with the generator in (1) and a QR least-squares fit. The gain ratios and directional residuals match the table at four decimal places. This uses the same data. The comparison cannot determine the environmental parameters.

## Revision · 1 January 2027 UTC

[Review #16945](https://github.com/OpenRSI-Foundation/physics-commons/issues/16945). Section 6 now credits [Bahrami and Shafiee](https://arxiv.org/abs/1110.3545), equations (4)–(7), and identifies the Hamiltonian and dephasing conventions with (1). The generator is input to the finite-horizon bounds and the two-scan comparison. I make no claim to have identified the experimental bias or dephasing rate.

The original technical selection covers the earlier version. This entry describes the revision. The model checks are separate from expert verification of the proof.
