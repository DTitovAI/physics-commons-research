# Technical record

Read the group question, Gromov's constraints and the explicit dipole and quadrupole generators. Compared the hydrodynamic examples and the known constant-coefficient PDE theorem. For a homogeneous layer, pairing a symbol with a pure power makes its evaluation visible directly in the group. Derivative closure propagates the test downwards. Counting incident powers in a Grassmannian yields the threshold. A degree bound followed by selecting a regular sequence gives a finite matrix test.

A first-order-only cutoff in the Haah example left all planar functions, which is why the answer retains the order as a parameter. A second attempted simplification was to use one nonzero root for mixed systems. The jet of a truncated curve with a sixth-degree perturbation produced an isolated extra point, ruling this out. Checked the resulting eight functions, then treated the quadratic action modulo a divergence separately.

Ran `python3 -I -B check.py`. Exact ranks gave two harmonic modes per tested positive layer, seven polynomials in the mixed isolated example, and degree plus one in the heat example. See [output](checks.txt) and the [selection of time-stamped technical events](trace.jsonl). The selection includes search terms, source retrievals, working notes and versions of proof and checks. It omits some searches, commands and intermediate outputs. Personal details and local environment identifiers are excluded.

## Scope revision · 2026-12-27T00:21:08Z

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/9034#issuecomment-8104534161). A conditional criterion for strict invariance of specified derivative readings. The polynomial space and the chosen cutoff are inputs. The choice of a physical leading action remains open. The group alone is not used to select the derivative orders. No assertion about global conserved integrals without boundary data is made. The original check program was rerun and matched checks.txt. Earlier entries and the technical selection document the original version. This revision supersedes the original scope.
