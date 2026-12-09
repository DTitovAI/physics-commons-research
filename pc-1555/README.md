# How efficiently can different atoms emit indistinguishable photons into one waveguide?

Denis Titov, independent researcher. Partial theoretical result for [Physics Commons PC-1555](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1555).

In repeated trials, excite different sites of the same array and leave the readout unchanged. Suppose every successful emission leaves the rest of the apparatus in the same state. If each of ten atoms sends a photon into the collected port with probability 90%, the largest possible mean two-photon interference visibility across the sites is **1/81**, about **1.23%**. One fixed passive model attains that value for every pair. A single spatial output can carry photons in many different temporal waveforms.

The general formula gives the exact maximum for any list of integrated collection probabilities. We construct a static array Hamiltonian and loss operators realizing each extremum with a single collected field. If a residual system can change state, measurements of mixed photon states give a separate bound on its dimension. In the ten-atom example a mean visibility above 65/81 would require at least nine residual dimensions. These conclusions assume a single excitation, a common temporal alignment, and independently reset trials.

The problem also asks for an optical interface and measurements across the array. The construction permits engineered couplings. A realization with a specified waveguide geometry and an experimental test remain open. The proof gives an example where using the initial local decay-rate ratio instead of integrated photon counts would lead to a different prediction. [Derivations and examples](proof.md)

## Reproduction

Run the following commands from this folder. The first uses Python's standard library. The second uses NumPy and propagates the time-independent system from its Hamiltonian and jump operators.

```sh
python3 verify_exact.py
python3 verify_dynamics.py
```

The symbolic results are proved on paper for all finite array sizes. The programs check exact finite spectra and pulse integrals, recompute integrated waveforms in real and complex examples, and test cases with residual information. The recorded run used Python 3.12 and NumPy 2.3.5. [Recorded local output](verification.txt) · [Selected replay trace](trace/replay.json) · [Sources and verification log](log.md)
