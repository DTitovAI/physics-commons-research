# Reproducing the restricted result for PC-534

Physics Commons acknowledged this issue for written review. The following computations are the submitter’s replays of OpenPhysics-Bench at revision `c8eaa2a1b604f4106a012d66f660644cbb6a8568`. An authorized reviewer can obtain the files at the pinned revision, retaining the verifier directory layout. [Pinned verifier, rules and reference](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000534/tests/verifier) · [Task statement at the same revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000534/environment/task)

SHA-256 fingerprints for the locally replayed inputs:

- `check.py` — `77808cc83201958cc93e5415770698f34ccf4b99d620357d0b32b39d9345e8c3`
- `records.json` — `e5a2526b6fa1a83b11a8e9b820b8a2b6383d0c2416c6864ed22d972081b552a4`
- `data/activation.json` — `2b2ae47aa69780047d6416190c992244f811b72e93955ba651bc1fd08da7c48a`
- `data/observations.json` — `34f905db0cccc38d3d1b4672469adf6c606196b3e4bd7e251fccae860769cc5e`

Run from this material directory, setting `VERIFY` to the recovered `tests/verifier` directory. The final line gives the benchmark’s verdict for the submitted certificate or model.

```sh
python "$VERIFY/check.py" submission
```

## Original measurements and scoring

The source is Richards et al.’s Figure3.zip. In `Data/cs50glyc/`, use `av_4.775_180315_cso_sbHeavy_47%_1.txt` for calibration and `av_7.162_180315_cso_sbHeavy_47%_1.txt` for assessment. In both files take zero-based rows 2000 through 6000 inclusive, column 2 (shear rate). The 4,001 samples are 4.096 ms apart. Multiply the decimal input rates by 10⁶ and round to the nearest integer. The public plotting CSV files yield the same 8,002 integer measurements. The matched loads are 4,774,644 and 7,161,965 µPa. The script below checks every integer against the pinned observation and reconstructs the calibration-only input bytes without redistributing the data. [Experimental archive](https://datashare.ed.ac.uk/handle/10283/3357)

```sh
python check_windows.py /path/to/Figure3.zip "$VERIFY/data/observations.json"
python "$VERIFY/check.py" reference
python "$VERIFY/check.py" submission
```

The reference weights are (1000,1000) permille and the fitted weights are (350,0). For each load, the two simulations start from zero using 32 and 16 µs steps. Rates and contact fraction use 10⁻¹² internal units, stress uses µPa, and activation is interpolated between nodes 0.0125 Pa apart. Arithmetic half-ties round toward positive infinity. For each observed and simulated series reconstruct the inertia-corrected mean stress for 3,985 overlapping 16-frame spans, sort each series and take the mean paired absolute difference, rounding upward to µPa. The loss for a load is the larger of the two grid results. The two stress errors must agree within 0.050000 Pa. The calibration loss limit is 1.214263 Pa.

For crossings, the calibration arm and trigger rates are 2 and 5.5 s⁻¹; the assessment rates are 4.25 and 6.5 s⁻¹. A crossing triggers once per arming. Linear interpolation gives a time rounded to ns. Each quarter must have at least two crossings, assigning interior-boundary events to the later quarter. Frequency is complete crossing intervals divided by the first-to-last crossing duration, rounded to µHz. Absolute error gates are 0.183105 Hz and 0.122070 Hz at the two respective loads. The weights give assessment losses 4.049543 and 4.051149 Pa, and frequency errors 0.007973 and 0.008750 Hz. The same replay gives reference losses 4.186106 and 4.190535 Pa.

The calibration-only selection input uses the ordered keys `load_micro_pa` and `shear_rate_micro_per_s`, compact UTF-8 JSON with no spaces and one final LF. File SHA-256 is `4ad21025819ea8a3a59aeb31dc52b2a6c92dc762144e0a82f49a620aa34be89f`. The archived commitment binds the two weights, solver and selection ranking. Priority of the private calibration over first assessment is author-reported. [Pinned calibration files](https://github.com/DTitovAI/physics-commons-research/tree/29171abe1328b27479c4c165f1863dc6a5bf38c0/pc-534)
