# Development and reproduction notes

2026-12-15 UTC. The [technical selection](trace.jsonl) contains task provenance, retained search programs and diagnostics, work on the proof, and reruns. Modification times identify retained files. The selection is not a complete session recording. The [search directory](search) adapts relative paths for standalone use. Final checks use the archived data, without rerunning an optimizer.

## Acquiring and testing candidate charges

I used the task's ten sizes and its own comparison numbers. For the initial spiral, the height is uniform on a grid and the angle is proportional to the arcsine of the height. Minimization uses a Cartesian gradient projected onto tangent planes, with separate normalization. The spiral alone gave about 455655.14 at 972. A second search used 12 even signed cyclic rotations with a positive product of the signs, including separate fixed orbits for the residue of the size. A mirror-restricted trial was poor. In the rotational run at seed 47 a basin near 455651.080935 appeared by trial 64 at 972. Relaxing the symmetry did not lower it beyond numerical noise. Searches from dihedral orbits improved some of the other inputs. No record was beaten.

I fitted all independent sign changes and cyclic coordinate permutations by matching nearest images of the **generated** 972 points. Two Newton updates with the rotational directions penalized reduced a floating gradient norm from roughly 0.00107 to around $1.4\cdot10^{-11}$. The first exact symmetry check exposed residuals near $10^{-33}$ on coordinate planes. I zeroed exported components below $10^{-18}$ in magnitude and repeated the checks. The proof uses exactly the final file, with individual normalization. It does not rely on a floating stationary condition.

The following optional commands illustrate the source search in a separate copy of `search/`. A compatible C++ compiler, Python 3, NumPy and SciPy are needed. The filename of the shared library is used by the Python wrapper. Fast arithmetic here is for finding candidates only. Optimizer and library differences can change the basin found. The Newton script expects to find the specified symmetric basin.

```sh
clang++ -O3 -ffast-math -std=c++17 -shared -fPIC field.cpp -o field.dylib
python3 shells.py
python3 tets.py 47 972,1,250 972,0,150 912,0,120 752,0,160 532,0,150 812,0,100 2000,0,35 2832,0,18 4352,0,9
python3 drings.py 532,5,1,220 752,5,1,250 812,5,1,240 912,5,1,200 1382,5,1,210 2000,5,1,50
python3 newton.py
python3 choose.py
```

## From samples to an all-degree obstruction

I optimized Legendre coefficients by fitting at Chebyshev grid points and adding cuts near stationary errors. Sampled minima could have missed sign changes. I lowered the constant by $2\cdot10^{-8}$ before rounding and tested exact signs after a chord-length substitution and subdivision. The ten tests are independent of the precision of the fit.

At 972 I then looked for an upper bound on the strength of the **method**. Discrete measures satisfying a small set of constraints produced large negative high moments. I stopped that search. Replacing points by bins uniform in the inner product makes each moment a sum over density jumps. The resulting analytic tail bound is essential. I used successively 230, 330, 490 and 650 subdivisions of the active range with an additional bin on either side. A cap around 455654.62 from the first trial did not even separate the stationary energy. The successive candidates were around 455641.62, 455637.45 and 455635.62. The last was fixed as a rational measure and verified, including all remaining degrees. This is also a useful distinction between the feasibility of separate moments and that of an actual cluster.

```sh
python3 lp27.py 532,96 743,128 752,128 812,132 912,144 972,128 1382,170 2000,200 2832,240 4352,285
python3 gen27.py
python3 smooth.py 650 1.98 6000
python3 mkbar.py 650
```

All our scientific data were generated here. The general practices of continuous sign testing and separating an example from an optimality claim recur in our other work. No post-cutoff input certificate or numerical bound was imported. The [source note](README.md) describes the excluded search item. The listing comparison concerns possible overlap for publication only.

## Validation

[Independent calculations](checks.txt) use the exact lower and dual tests, the 972-point certificate, and an independent outward-rounded calculation for the ten upper endpoints. Two runs of the official checker on the final decimal arrays agreed on numerical verdicts. The [first full output](check_output.txt) gives the built-in record version. The local reviewer should run the programs from [README.md](README.md) to evaluate the mathematical claims.

## Geometric stress test of the obstruction

After the LP certificates were fixed, the first two occupied bins gave mass 5.984278965648 in a narrow annulus. The planar edge cap alone is too weak. I checked when a low-degree vertex of a triangulated hull can be surrounded by faces with all edges in the annulus. The angular bounds require at least two exceptions among the edges. Deletion in the short-pair graph extends the inequality to arbitrary configurations. The result eliminates this particular density, without implying a strict numerical improvement on reoptimizing. This last derivation uses just the generated measure and elementary geometry.
