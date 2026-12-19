# Two recurrent routes in the Hénon–Heiles return map

Denis Titov · Independent researcher · [OpenPhysics-Bench 30](https://openrsi.foundation/openrsi-physics/#task-henon-heiles-chaos)

**Partial result.** For scoring, use [submission](submission/certificate.json) at 129/2500 only. The [official output](check_output.txt) is L3. The additional claim for mathematical review is a uniform lower bound above 0.02199011 per return on an explicit interval of radius 10⁻³⁰ about that value, with two orbits of every least return period at least 200. See the [argument](proof.md). The additional checks are separate from the scoring verdict.

## Reproduction

Obtain the [authorized task package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/henon-heiles-chaos) under its terms. Let TASK30 be the path to the directory containing tests. The official single-energy checks read only the indicated directories. Run in this folder on a system with Python 3.12 and support for fork (for the band calculation). Keep assertions enabled.

```sh
export RSI_CHECK_WORKERS=6 BAND_WORKERS=6
python3 -I "$TASK30/tests/check.py" submission
python3 -I "$TASK30/tests/check.py" two-stops
python3 -I exact.py
python3 -I band.py "$TASK30/tests/check.py" submission 1e-30
python3 -I band.py "$TASK30/tests/check.py" two-stops 1e-28
python3 -I band.py "$TASK30/tests/check.py" connectors 1e-30 connectors
```

[Second verdict](second_output.txt) and [uniform tests](bands.jsonl) are included. The last command deliberately checks only the 24 connecting relations and their domain. Those windows can overlap. Their role in counting is justified by separate exact marker tests. Do not send that folder as a scoring file. The two main rational-energy runs do not rely on the supplemental code.

### Optional search replay

Use NumPy 2.2.6, SciPy 1.16.3, mpmath 1.3.0 and a C++17 compiler. The floating-point search is platform sensitive. The input to verification is fixed in the repository.

```sh
mkdir -p build
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
clang++ -O3 -std=c++17 -fPIC -shared orbits.cpp -o build/hh.so
clang++ -O3 -std=c++17 -fPIC -shared -ffp-contract=off precise.cpp -o build/precise.so
export HH_LIB="$PWD/build/hh.so" HH_PRECISE="$PWD/build/precise.so"
python3 excursion.py .0516 build/one.json 0 64 64 .525 1.04 1e-23 1.115 .5
python3 geometry.py .0554 build/two.json 50 50 50 50 1.05 1.08 1e-20 1.22
python3 wire.py build
cmp submission/certificate.json build/one.json
cmp two-stops/certificate.json build/two.json
cmp connectors/certificate.json build/certificate.json
```

The three files regenerated identically here. The [log](log.md) and [selected technical history](trace.jsonl) document attempts and corrections. The history contains versions that did not work.

## Comparison and sources

The task's November 3, 2026 cutoff was observed in deriving the result. The task description, including its section and covering predicates, and the supplied evaluation program are the scientific inputs. The covering framework is the one attributed in the task to Zgliczyński and Gidea, [Covering relations for multidimensional dynamical systems](https://ww2.ii.uj.edu.pl/~zgliczyn/papers/wts/cov.pdf), [J. Differential Equations 202 (2004)](https://doi.org/10.1016/j.jde.2004.03.013). The 2004 paper was consulted for attribution after deriving the argument. Section 2 gives the mixed-chain degree argument directly. No proof data, source code from papers, prior submissions or other solvers' files were used to generate the input. Interval routines from the authorized evaluator are used for verification. The task package is not redistributed.

Post-freeze scope comparison only, after the mathematical files had been fixed. [#176](https://github.com/OpenRSI-Foundation/physics-commons/issues/176) reports 0.05133, [#243](https://github.com/OpenRSI-Foundation/physics-commons/issues/243) reports 0.0460527475 as a post-benchmark result, and [#873](https://github.com/OpenRSI-Foundation/physics-commons/issues/873) reports 0.051295. All are lower energies. A certificate at another energy does not settle this one. This contribution concerns the uniform interval, the two sign-coded returns and the period count. It makes no record or priority claim.
