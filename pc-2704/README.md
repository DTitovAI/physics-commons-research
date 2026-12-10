# A sufficient power-law threshold for protecting a topological ground space

Denis Titov, independent researcher. Written result for [Physics Commons PC-2704](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2704), 10 December 2026.

Consider periodic spin lattices in dimension $D\ge2$. Initially the Hamiltonian has finite range, and measurements on regions of diameter at most $b_0L$ cannot distinguish its ground states. Turn on two-body couplings bounded by $J(1+r)^{-p}$ along a path on which the gap above the low-energy band has a uniform positive lower bound. If $p>2D$, the local distinguishability on any smaller fixed fraction $bL$ and the band width both vanish. Each is $O(L^{-\eta})$ for every fixed $0<\eta<p-2D$. In dimension two this includes $p=5$, outside the requested $p>6$ range. The argument gives a sufficient condition and an algebraic error bound. The optimum threshold and a general exponential bound remain open.

The proof first removes the farthest physical couplings with a controlled error in total energy. For the remaining path, the exact unitary transporting the low-energy space can only enlarge a measurement region by a sublinear distance up to a rapidly decaying error. A short proof suffices for $p>3D$. An interaction-picture induction on block size reaches the full range $p>2D$. [Written proof](proof.md)

## Reproduce the finite checks

Run the Python commands from this directory. They require Python 3.9 or later and use only its standard library.

~~~sh
python3 verify.py
~~~

The saved output covers rational parameter choices, geometric comparisons on periodic blocks, finite toric codes and a band projection with rational matrix elements. [Expected output](verification.json)

One control uses the toric code on a $4\times4$ periodic square. Let $e_0,\ldots,e_3$ run around a horizontal cycle and perturb by $t(Z_{e_0}Z_{e_2}+Z_{e_1}Z_{e_3})$. Each term flips the same four stars, raising the unperturbed energy by 8. Their product is the logical loop $Z$. In a logical sector $z=\pm1$, the ground vector and its defect partner form a two-dimensional invariant space with diagonal energies 0, 8 and off-diagonal $t(1+z)$. For $0<t<1/2$ the original four-dimensional band stays isolated by min–max. The width becomes $\sqrt{16+4t^2}-4$. A star has expectation 1 in one sector and $4/\sqrt{16+4t^2}$ in the other. The script checks the eigenvectors, splitting and a local observable exactly at 74 input pairs with rational eigenvalues. Thus finite tori can exhibit both effects whose decay the theorem bounds.

Four auxiliary lemmas were checked with Lean 4.35.0 and mathlib. From a mathlib checkout using that toolchain, run the following command with the path to the included file.

~~~sh
lake env lean /path/to/pc-2704/submission/Solution.lean
~~~

The Lean file verifies scale choices, two parameters for the physical-time bound, the transfer of band width from endpoint shifts, and a block-buffer inequality. The locality induction and the full theorem are in the written proof. The official participant package requires authentication and returned HTTP 401 in this run. There is no official checker output or score. [Local Lean output](lean-check.txt) · [Verification log](log.md)

## Sources

Gong and colleagues raised the question of stability in their 2017 paper on area laws. We use the exact spectral flow of Bachmann and colleagues and the physical-time estimate in Theorem 6 of Teufel and Wessel. The interaction-picture construction is related to work of Tran and colleagues. Additional comparisons are given at the end of the proof. [Gong et al.](https://arxiv.org/html/1702.05368) · [Bachmann et al.](https://arxiv.org/abs/1102.0842) · [Teufel and Wessel](https://arxiv.org/html/2507.03319v2#S3) · [Tran et al.](https://arxiv.org/abs/2103.15828)
