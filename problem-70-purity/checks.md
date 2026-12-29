# Replay of local checks

29 December 2026 UTC. Each command starts in the parent directory of its linked input. For Lean use a Lean 4.35.0 Mathlib project and supply the absolute path to the file instead of its basename. Python 3.12.14 was used with NumPy 2.2.6.

All listed runs exited with code zero and empty standard error. Record checksums below are SHA-256 of the individual inputs. The manifest covers helper modules. Finite matrix experiments serve as diagnostics. The analytic implications require the written arguments.

- [certify.py](certify.py) · 19:26:56 UTC · [Output](certify.out)  
  `python3 -B certify.py`  
  `2d28bcb9322215ed16be62a7c8109ace6add70ec179849cd3cff6b4c46eaaf4d`
- [crosscheck.py](crosscheck.py) · 19:26:56 UTC · [Output](crosscheck.out)  
  `python3 -B crosscheck.py`  
  `db1d237aa7f83e4422dba7c697b24b9075975f6df032db55d1efd6988106049b`
- [matrices.py](matrices.py) · 19:26:56 UTC · [Output](matrices.out)  
  `python3 -B matrices.py`  
  `004daf15211008548a9165757120aeb421e055f302d7f1f7b2ba4a59ebb85369`
- [submission/Solution.lean](submission/Solution.lean) · 19:26:56 UTC · No output  
  `lake env lean Solution.lean`  
  `7caa91b1b3ae55cd198c531f7b490bf0a1b9438ca6649d0bb6c8f66c423b730d`
