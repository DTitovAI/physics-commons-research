# Development notes

1. Compare the local Biot–Savart kernel with a circulation difference. Keep its sign through integration on horizontal disks.
2. Fix both terminal data of the radial potential at the cutoff. Integrate its mass and place an adversarial exceptional set in the center. Recover an actual vorticity by prescribing the curl derivative.
3. Compare fields related by a rotation of values. Estimate the cost of replacing the magnitude with its central value separately.
4. Differentiate fixed-axis stretching through the pressure Poisson equation. Bound the moving-axis remainder on an explicit interval. Check independently via the vorticity equation and test both unequal horizontal curvatures and equal ones.
5. Run exact rational and floating-point tests and check the scalar lemmas in Lean. Remove the unused typeclass warning. See the selected UTC record for source metadata, file versions and test outputs. It is not an exhaustive record of exploratory searches.
