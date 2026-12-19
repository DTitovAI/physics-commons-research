# PC-90447 · Exact finite determination of the controlled level

Denis Titov · Independent researcher · DTitovAI

The [proof](proof.md) gives a bounded formula (8), a period table (10) and the two-target third-level calculation (11). [Review notes](review.md) separate prior claims from proposed additions. The generic algorithm is extremely large. Only the specialized calculation and the listed sanity checks were executed.

Run from this directory using Python 3.12 and a C++17 compiler, with assertions enabled.

```sh
python3 -B check.py
c++ -std=c++17 -O2 -Wall -Wextra two.cpp -o two
./two
```

The Python standard-library tests cover the permutation identities, full Pauli recursion on monomial examples and a small dyadic alphabet. The C++ calculation partitions all 92160 labels in Section 7. A cached pair is an ordered pair of four-dimensional matrix blocks. The height zero output denotes a mathematical exclusion by the power test. It never denotes a timeout. See [output](checks.txt).

The final JSON is from [Qingyun Qian's example verifier](https://github.com/QingyunQian/OpenProblemHunter/blob/cd5ce056cee3b1593b62245e8540d7859fdd4a9a/proposals/clifford-hierarchy-level-controlled-higher-level-gates/verify.py) on the last example in Section 7. Read the example object from the field `check_json` in [trace.jsonl](trace.jsonl), save that object as example.json and run `python3 -I -B verify.py --check-json example.json` with the linked script. This example uses floating point and checks the lower witness alone.

[Process notes](log.md) · [technical record](trace.jsonl) · [checksums](SHA256SUMS). The technical record is selective and includes superseded drafts. Use the files in this directory for the final statement.
