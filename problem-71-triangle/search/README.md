# Reproducing the certificate search

All files here implement discovery. Verification in the parent directory uses just the integer tables and the proof. Work in a **copy** of this directory, with C++17 and Python. The run used Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1 and the HiGHS linear programming solver through SciPy. The optional linear comparison also uses python-flint 0.9.0.

```sh
export VECLIB_MAXIMUM_THREADS=1
c++ -O3 -std=c++17 orbit.cpp -o orbit
./orbit
python3 m2.py
python3 fastblock.py
python3 solve.py .059 5600 .18 .95 white > white.log
python3 solve.py .02365 4500 .18 .95 readout white0.059_0.18.npz > readout.log
python3 dual.py .0236 .0594 rebuilt.json 18000 white0.059_0.18.npz readout0.02365_0.18.npz
python3 linear.py 0 second-ideal.json
```

From the parent directory check the generated files with `python3 -I replay.py --full --certificate /path/to/rebuilt.json` and `python3 -I linear/check.py /path/to/second-ideal.json`, substituting the local filenames.

## Construction

1. `orbit.cpp` partitions assignments under copy, source-type and symbol permutations. The numerical search uses the order $(Z_0,Z_1,c)$ defined in [the proof](../proof.md). `proj.py` builds linear constraints from the two disjoint triangles and the uniform independent singleton. Its variables assign equal mass to each element of a given orbit. This is a convenient linear relaxation for discovery.
2. Test two families of necessary positive semidefinite moments. For fixed $c$, use the joint table of $Z_0,Z_1,c$. For the second moment use the joint law of $Y_0,Y_1$, summing the two missing outputs. Symmetry gives seven representative values of $c$. `m2.py` and `fastblock.py` reduce the second matrix to blocks under a commuting subgroup. `scale.py` changes coordinates based on the counts of equality patterns in the embedded triangles.
3. `solve.py` alternates affine projection and updates of the negative parts of the moment matrices and mass vector. The first run searches the joint-noise path. The second warm-starts on the independent-noise path. The two optimization arguments .059 and .02365 are trial points for the numerical search only. The claim follows from the final replay at explicitly specified rational parameters.
4. `make.py` factors the negative parts with sign reversed, restores scales and averages their scores over orbits. `dual.py` uses a linear program to combine the two sets of squared features with the scalar tables. The objective maximizes the worst slack over the two target laws. It stacks rescaled factors, rounds them to integers and refits the scalar tables with the rounded factors fixed. A nonpositive numerical slack stops export. A positive one only creates a candidate.

Eigenvectors, the sparse norm estimate and the linear program can vary across numerical runs. Check every exported candidate exactly. The [clean rerun](../trace/rediscovery/) produced different bytes but certified the same stated region. The [original witness](../submission/certificate.json) is the one used for the numerical constants in the proof.
