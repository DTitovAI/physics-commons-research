# Photon-count precision with a finite-capacity quantum memory

A passive ancilla storing at most \(d\) excitations puts the entire time record between two free photon-loss processes. For an initially excited atom in a thermal cavity this determines the exact exponential tail rate of the emitted-photon count at every time, uniformly over excitation-conserving Hamiltonians. Applied to six resolved bins, the comparison raises the kinetic lower bound on relative variance from 1.63461176 to 1.65971291. Direct computation gives an enclosure of the actual relative variance at 1.676362324. [Proof and primary sources](proof.md)

- [Registered certificate](submission/certificate.json) and [original checker output](check_output.txt)
- [Six-bin probability intervals](six-bin-check.json), [tail-completion code](precision.py) and [result](tail-enclosure.json)
- [Rigorous independent full-count computation](moments.py) and [result](moments.json)
- [Complex Hilbert-space check](conservation_check.py) and [output](conservation.json)
- [Work log](log.md) and [redacted execution trajectory](trajectory.jsonl)

From this directory, run `python3 moments.py` and `python3 precision.py` with the Python standard library. The independent calculation `python3 conservation_check.py` needs NumPy and SciPy. The Physics Commons registered verifier reads the `submission` directory. Its reported score concerns the capped six-bin ratio. The analytic comparison and full-count calculation have separate proofs and checks. [Physics Commons PC-419](https://openrsi.foundation/openrsi-physics/#commons/p/PC-419)

Original research materials by Denis Titov, CC BY 4.0.
