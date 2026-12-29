# PC-976 · Energy and momentum from two low spinor modes

**Partial result for PC-976 under strict inward convergence.** A smooth closed spacelike surface must have strictly converging future inward light rays ($B=-\theta_k>0$ everywhere). The outward expansion may have either sign and may vanish. Positivity assumes a compact connected spacelike spin filling with this sole boundary and the dominant energy constraint. No universal choice among all quasi-local masses is claimed.

The algorithm uses the intrinsic surface spin connection, the two expansions and the normal connection. With the norm in (1), solve the first two levels, counting multiplicity, of one self-adjoint elliptic problem. Their sum, difference and product give the energy, momentum magnitude and squared mass via (3). Use a reference pair and (4) for axes. The calculation needs no exterior or isometric embedding.

- [Proof](proof.md) gives the conventions, theorem, domain, frame rule, positivity, flat case, strong-field examples, distinction from one earlier prescription, spatial and null four-vector limits, and local matter normalization.
- [Prior work](sources.md) identifies the input inequality and the scope of the contribution.
- [Internal review](review.md) and [test details](tests.md) separate the analytic proofs from checks on finite spaces.
- [Technical log](log.md) and [selected technical record](trace.jsonl) give the development and reproduction information. [File digests](SHA256SUMS) cover all other files.

Run with Python 3 and the standard library. No downloads or external input files are needed.

    python3 -IB check.py
    python3 -IB stress.py

See [algebra output](check_output.txt) and [spectral output](stress_output.txt). No official checking program is listed. The result needs specialist review.

[Follow-up #13531](https://github.com/OpenRSI-Foundation/physics-commons/issues/13531) keeps both components. Its rule changes some values even on the common domain. This submission concerns the original one-component formula only.
