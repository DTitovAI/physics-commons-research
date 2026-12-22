# Development log, 2026-12-22 UTC

The companion technical selection gives file modification times and selected contents. Experiments used local files under work. For the finished certificates follow README.md.

1. Read the benchmark statement and installed official checker. Search question for the mathematical part was equality and obstruction to a larger value. The order-four literature was background. No external Gram data were used.
2. Ran python work/per.py with NumPy, SciPy, CVXPY and Clarabel. Compared six dense polynomial SDPs with angle minimization from 55 starts. Matched cases gave 1.5, 7.5 and 6.25. Other cases left large differences, e.g. about 6.436 versus 6.548. Ran python work/fourier.py and python work/sym.py. The exact frequency classes led to a candidate reflected extremum, requiring a global check without assuming reflection.
3. Ran python work/kkt.py on an orbit basis. Choosing the largest orbit as a coefficient pivot failed the integer divisibility test. Choosing the smallest produced integral matrices. Newton refinement gave residuals below 1e-85 in all three cases. A residual supplies a center only.
4. Built the independent angle test cover.cpp and ran clang++ -O3 -std=c++17 problem-20/cover.cpp -o work/cover followed by work/cover < problem-20/centers.txt. Counts 83410080, 80229600, 78270656. Recompiled with -fsanitize=undefined -fno-sanitize-recover=undefined. Identical transcript.
5. Ran python work/finalmodel.py. For three cases rounded the Gram entries to quarters. For the other three rounded the parameters to multiples of 1e-36 and reduced the margin by 32 such units. Ran python3 -I -B check.py /absolute/path/to/submission with the unmodified benchmark checker. L4, score 100, six exact certificates. Ran python3 -I -B problem-20/verify.py to check the Fourier expansion, convex neighborhoods, dual bound and exact contraction separately.
6. Compared result descriptions with Physics Commons after these tests. The separation was already known in issue 147. The aim of the present submission is exact characterization, with isolation and optimality proofs.

7. A negative control on a separate copy set the upper left entry of the C5 matrix to zero. The official program rejected the coefficient identity. A narrower cover is recorded in review.md.
