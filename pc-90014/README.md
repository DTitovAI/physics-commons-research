# PC-90014 · Stirring on a periodic square

Denis Titov · Independent researcher · DTitovAI  
8 December 2026 · AI-assisted work with OpenAI Codex (GPT-6)

**Result under criterion (a).** The same unmodified scoring program that gives **0.00762911** for Walter Lehn's published protocol gives **0.00703489** for [this protocol](submission/protocol.json), a **7.789%** reduction. The cutoff in [proposal #307](https://github.com/OpenRSI-Foundation/physics-commons/issues/307) is 0.00762148. The [pinned run](check_output.txt) returns valid, new_record and zero rescaled slabs. This is a local comparison on MIX-T2-K4. It is not an acceptance or grading decision by Physics Commons.

**Separate rigorous calculation.** For the same protocol a direct integer [residual proof](proof.md) gives $M\le 0.007034886323$ for the exact continuum advection–diffusion equation. The [integer transcript](integer.txt) reports the two bound terms and the hash of all 8,801 integer outputs. This is an upper bound for one feasible protocol and hence for the minimum. No lower bound, solution of (b) or (c), or optimality claim is made.

Submission SHA-256: `9c7ee284b0b9b05613c78d0b77c7fc009011950046309d001cb3712a87d61db4`

## Check the frozen result

Run in this folder. Python 3.12.14, NumPy 2.3.5 and Apple Clang were used. The integer verifier requires only the Python standard library and a C++17 compiler with signed 128-bit integers. No GPU or Accelerate is needed to check the score or the bound.

~~~sh
c++ -std=c++17 -O3 residual.cpp -o residual
python3 -I -B certify.py submission/protocol.json ./residual 192
python3 -I -B verify.py
~~~

The first Python command recomputes the full bound and transcript hash. Compare to [integer.txt](integer.txt). The second performs separate small-box and rejection tests, recorded in [verification.txt](verification.txt). The program will reject out-of-range intermediate values. Do not use optimized Python mode to run tests.

For the numerical benchmark, obtain the [original repository](https://github.com/xallace/physics-commons-p5/tree/499cfb5c9d8282c2e0ecb1a679bb8f4900e22e66) at the exact revision below. Run the following from this folder with NumPy installed.

~~~sh
git clone https://github.com/xallace/physics-commons-p5.git work/upstream/source
git -C work/upstream/source checkout --detach 499cfb5c9d8282c2e0ecb1a679bb8f4900e22e66
python3 -I -B work/upstream/source/check.py work/upstream/source/record/record_submission.json
python3 -I -B work/upstream/source/check.py submission/protocol.json
~~~

Compare the last JSON lines with [the reference](trace/baseline.log) and [the new run](check_output.txt). Runtime and low-order floating digits can vary. For exact input reconstruction using only the supplied frozen optimization vector, run `python3 -I -B work/reexport.py`. The JSON itself is the authoritative input for both checks.

## Reproduce the search, optionally

The optimizer is separate from verification. Its C++ FFT implementation uses macOS Accelerate. After the clone above, run in a fresh working copy:

~~~sh
clang++ -std=c++17 -O3 -ffast-math -mcpu=native -dynamiclib -framework Accelerate work/flowb.cpp -o work/flowb.dylib
python3 work/flowb.py
python3 work/lbb.py work/b initial 750 7 61 2 10 128 0.00028
python3 work/lbb.py work/c work/b.npy 700 7 61 2 10 150 0.00023
python3 work/grid.py work/c.npy candidate.json
~~~

The run uses a 128 by 128 grid, square cutoff 61, two substeps per slab and degree 10. The objective is squared normalized mix-norm. The search uses a continuous adjoint with Simpson quadrature, normalizing the 80 weighted variables on each slab and differentiating through that normalization. We restarted L-BFGS once, changing its history from 128 to 150. The search objective and gradients are approximate. Different FFT implementations and line searches need not reproduce the last vector. We therefore supply [the exact final vector](trace/final-vector.txt), [the export code](work/grid.py) and the fixed protocol. The export normalizes each row, shrinks the field by a factor $1-2^{-29}$, rounds coefficients to multiples of $2^{-38}$, checks the budget and writes exact decimal expansions.

## Credit and provenance

Walter Lehn provided the problem, seed, pinned checker, and the adjoint and L-BFGS strategy in [the original materials](https://github.com/xallace/physics-commons-p5/tree/499cfb5c9d8282c2e0ecb1a679bb8f4900e22e66). I used those materials, including the record file, optimizer source and log. The search is a continuation of that public protocol with a separate implementation. The integer verifier takes the residual strategy from the proposal and implements coefficient-wise error bounds using integer arithmetic. See [log.md](log.md) and [the technical record](trace/README.md).

Background consulted: [Lin, Thiffeault and Doering](https://arxiv.org/abs/1009.0834), [Hu et al.](https://arxiv.org/abs/2601.06294). The comparison is specific to the fixed [Physics Commons task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90014).
