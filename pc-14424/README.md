# PC-14424 · Hadamard permanents at powers of two

**Partial result.** For $n=2^k$, $k\ge2$, we determine the minimum of the 2-adic valuation of the permanent over all real Hadamard matrices of that order. It equals $n-k+\min(k-1,8)$. An explicit construction attains the minimum for every $k\ge10$. It disproves the general divisibility property raised by [Wanless in 2005, pp. 429–430](https://users.monash.edu.au/~iwanless/papers/wangconjLAMA.pdf#page=3), with an unbounded deficit. A second theorem proves nonvanishing for every matrix at certain orders, including 768. Wang's question in [PC-14424](https://openrsi.foundation/openrsi-physics/commons/p/PC-014424/) remains open.

Read the [proof](proof.md) and [internal review](review.md). The order-512 graph calculation is due to [Fimeyer](https://github.com/AlexisFimeyer/wanless-counterexample/tree/64c4b7b6f40a51be21ed44c43f501658f891de36). The derivation here includes a finite computation covering multiple precisions and a construction using four compatible sign matrices of order 32. The verification of the universal lower bound and the verification of attainment are separate.

## Reproduction

Use standard Python 3.9 or later with assertions enabled in this directory.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). The first program checks the finite identity in §3 of the proof. The second verifies (6), the 64-type counts and several consistency tests. There is no external numerical input. No full permanent of order 512 or 1024 is evaluated.

An optional direct test enumerates the row triples of the order-1024 witness. On a system with a C++17 compiler, use the following in a directory with a free output name.

~~~sh
c++ -O3 -std=c++17 literal.cpp -o literal
python3 -I -B crosscheck.py --literal | ./literal
~~~

The binary matrix uses 1 for a negative sign. The expected result is $X$ even, $Y$ odd, 38,341,896 triples and 271,904,701 complete four-sets. Every such four-set is counted at its last triple in lexicographic order.

The [work log](log.md), [selected technical events](trace.jsonl) and [checksums](SHA256SUMS) document the package. The tests are internal. Physics Commons lists expert verification for this problem.
