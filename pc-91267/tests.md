# Reproduction

Run **python3 -IB check.py** and **python3 -IB stress.py** in this folder. Both use the standard library and require assertions. See [check.py](check.py), [its output](check_output.txt), [stress.py](stress.py) and [its output](stress_output.txt).

* The first script recovers the projected ambiguity reported in #12356. It then creates two artificial two-endpoint faces where erasing the time coordinate permits an exchange of the two mixed masses. Restoring time distinguishes them. These data test the algebra of a face only. No realization as a smooth trajectory is assumed.
* It solves the logarithmic derivative equation directly on 7,008 rational configurations and checks the gap formula and signs. On 126 finite supports it tests monotonicity through changes of extremal points, including ties.
* The second program checks the short-increment formula on nine polynomial moments and rejects a wrong coefficient on the even moments. It checks the flux substitution for both signs directly. The 16-pulse example uses identical disjoint smooth bumps, so the Fourier factor for the centers has squared modulus fixed by their difference multisets. The center sets are distinct even up to reflection and translation. This tests why recovery of the trajectory is too strong a target.

These are auxiliary tests. The proof of the implication for arbitrarily many points is analytic. There is no official automatic verdict in this expert task.
