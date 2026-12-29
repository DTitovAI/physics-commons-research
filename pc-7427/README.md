# PC-7427 · Finite-power capacity of a spectrally filtered Kerr fiber

**Partial result for PC-7427.** Capacity characterization for the physical channel in [§1](proof.md). The group-velocity phase is quadratic on the whole frequency axis. Kerr evolution and flat in-band optical noise act continuously, with distributed spectral attenuation $a\omega^2$ for every fixed $a>0$. Launch and coherent reception have sharp bands. There is positive detector noise and only a total mean launch-energy constraint.

The [proof](proof.md) gives converging finite-block lower and upper capacity bounds in (5) and a single full-band limit with a polynomial number of propagation modes in (19). At a unit-power budget, with the normalizations in (4), a certified achievable bound exceeds 1.30 bits per complex time slot. The second example lowers both noise variances and gives over 2.40. Separately, §9 certifies communication with the actual energy per slot approaching the budget. These lower bounds do not evaluate the optimizer.

The theorem is specific to the stated link. It requires positive filtering. The [follow-up #13428](https://github.com/OpenRSI-Foundation/physics-commons/issues/13428) also treats the unfiltered defocusing channel with the specified receiver. The focusing case without filtering is outside both theorems. The [comparison](sources.md) credits the earlier bounded-dispersion solution. See the [internal review](review.md) for the main stress tests and the [log](log.md) for the selected research record.

## Reproduction

Use Python 3 with the standard library, with assertions enabled, from this directory.

```sh
python3 -IB check.py
python3 -IB stress.py
```

Compare [rational checks](check_output.txt) and [diagnostics](stress_output.txt). The first script checks the numbers in §§7 and 9. The second independently tests finite identities in §§4, 7 and 8. The convergence and coding claims require reading the mathematical proof. [File hashes](SHA256SUMS).

The proof incorporates the corrected radius $R=\sqrt{C_0 l}$ in the estimate after (11). The capacity formula and the stated numerical bounds are unchanged.
