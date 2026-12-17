# UTC technical log

The complete stream of calls and outputs is retained separately. This log indexes the technical steps and calculation files. All times are UTC.

## 2026-12-17T22:42:39Z

Inventoried the initial directory and hashed and read START.md and rules.md. The first listing used long format. Omit ownership fields and the non-UTC display of file modification dates from a public copy of that listing, with marked redaction. Initial files and byte counts were START.md (2549), rules.md (1165).
The local restrictions notice records source revision be95b67d47489dbe972a2cbd52e68f862fc92a4e and SHA256 d21a4c5baaea0761a9228376fe4603c4c666155f657c8a594af374e59b1ca813. It gives a cutoff of 2026-11-27 and excludes redistribution of gated material. This computation uses original mathematics and implementation only, offline. No searches, papers, external code, tables, or datasets.

## 2026-12-17T22:42:52Z

Created LOG.md and INITIAL.sha256.

## 2026-12-17T22:43:19Z

Checked local tools. Python 3.9.6 with standard library, no installed mathematical solver, Apple clang 17, ten online processors. An original small exact or certifying optimizer is an option.
For qutrit Weyls, the nonidentity expectation of a depolarized Strange state at noise 1/3 is t = -1/3. A rank-three stabilizer code has isotropic C of dimension n-1 and logical Weyls indexed by C^perp/C. For an extended character chi of C^perp let D and T be the signed t-weight sums on C and C^perp. Output fidelity against Strange is (1-T/(3D))/2. The identity channel reaches 7/9. Its optimality is equivalent to 5D+3T >= 0. Each larger noise is a convex mixture of the endpoint and the free maximally mixed state. The initial possible certificate uses ordinary weight enumerators of C, C^perp and their character kernels.

## 2026-12-17T22:43:44Z

Refined candidate relaxation. Write A,B for total counts at input weight i for a stabilizer Choi state with output identity or nonidentity, and X,Y for corresponding signed counts. K is the input Hamming transform with columns (1+8x)^(n-i)(1-x)^i / 3^(n-1). Then A+B=KA, R=KX counts the syndrome coset of C^perp, P=K(X+Y)/9 counts the distinguished coset of C inside R. A,B dominate their signed sums, which are at least minus half their respective totals. In addition to positivity of P and R-P, use products of local parity projectors. Their coefficients are obtained using columns (4+2x)^(n-i)(1-x)^i on 4X+Y and 2X-Y. Consider separately the trivial character, nontrivial output only, and nontrivial on C.

## 2026-12-17T22:44:43Z

Created lp.py, an exact rational LP prototype with signed and unsigned enumerator constraints. Ran for n=2..9. Negative relaxed minima begin at n=7 for centered codes, n=5 for shifted outputs and n=4 for nonzero syndromes. Inspecting extrema.

## 2026-12-17T22:45:21Z

Examined n=9 LP extrema and imposed minimum Choi support d>=3,4,5,6. The relaxation proves the bound for d>=5 and for d>=4 with zero syndrome, but permits negatives otherwise. Alternative finite enumeration via a hyperplane in a length-nine maximal isotropic H. There are 3280 hyperplanes per H before symmetry reduction. The translated H basis gives three probabilities on each line in H dual. For an excluded outcome a and other outcomes b,c, Cauchy-Schwarz proves the desired bound if 7w(a)>=2(w(b)+w(c)). Furthermore parity is the sum of the four excluded outcomes in the four bases through the chosen central point minus identity.

## 2026-12-17T22:45:55Z

Orbit mass estimates using 2 prod(3^i+1)/(24^n n!) are 105.84, 9645.11, and 2373099.29 for n=8,9,10. A stronger filter follows by averaging excluded outcomes. Any violation forces p_a<1/9 in some maximal basis H, hence 8w(a)<w(b)+w(c), so min w < max w/4. Only such bases and lines require a full matrix-element check. On a line F=(w_b+w_c-2 Re(z M_bc))/(2 (w_a+w_b+w_c)). A disconnected H has product w and off-diagonal M.

## 2026-12-17T22:46:38Z

Created sample.py to explore the filter, a seeded random ternary graph generator with integer Fourier transform in Z[omega]. Among 15 density-0.67 length-nine samples, no w passed 4w<max w. Sparser samples sometimes had thousands of possible minimum outcomes. Use graph codes (I | G), G symmetric, diagonal zero. Cover length n+1 by appending any column u to G and its transpose as a row. The hyperplane u^perp in the previous H is the surviving subgroup, and the added factor represents the unique one-qutrit purification up to local symplectic changes. For connected graphs there is a measurement leaving the other graph connected (remove a leaf of a spanning tree). Plan to compare graph codes via support dimensions and linear equations for local symplectic maps with explicit witnesses.

## 2026-12-17T22:48:07Z

Created cover.cpp. Compiled with clang++ -O3 -std=c++17 and launched ./cover 9. Generated connected covers up to length eight (1,1,3,5,21,73,659 rows for lengths 2..8). Each pruned graph has a verified permutation and matrices of determinant one intertwining the row spaces. Permutation pruning via cut ranks only increases duplicates if overly strict. Formula for graph matrix entries with central a and other b=a+u, c=a-u: multiplied by 9^n, the c,b entry is the Fourier sum over z of (-1)^w 3^(n-w) omega^(-a.z) with w=wt(z,Gz+u). Use an absolute-value test allowing arbitrary phases whenever possible.

## 2026-12-17T22:49:39Z

cover.cpp completed n=9 with 17589 rows after 2161520 extensions, 4115883 candidate comparisons and 17273020 linear trials. Saved hashes in covers.sha256. Created kernel.h and counts.cpp, compiled and ran ./counts 8 lines and ./counts 9 lines. For n=8 there were 6574471 lines passing 8w_a < w_b+w_c in connected representatives. For n=9 there were 223197630, with none on Choi bases of minimum support at least four. These numbers include simultaneous sign reversal. A possible simplification for disconnected graphs uses per-component normalized coherence |M|/sqrt(w_b w_c); a product at most 5/9 suffices. For a singleton the largest coherence is 3/4, attained only with excluded outcome zero.

## 2026-12-17T22:50:47Z

Created coherence.cpp, compiled and ran ./coherence 8. It evaluated all distinct directions and centers up to signs in connected representatives on two through eight sites. The highest normalized coherence increases to 0.988372. A universal bound of 0.75 is false from size four. Instead use size-dependent integer upper bounds in thousandths (750,686,750,834,893,955,972,989). Products for three or more active components are small enough for the 5/9 criterion. For two components enumerate all pairs above the necessary coherence thresholds, with both alignments of the two noncentral probabilities. The preliminary singleton comparison recorded zero failures.

## 2026-12-17T22:51:15Z

Created verify.cpp, compiled and launched ./verify 6. Connected cases through size eight passed exact integer tests, with a single zero gap at one site. Bounds on squared normalized coherences use the verified thousandths and exact cross products. All 67 partitions with at least three active components passed by multiplication, and 3808 retained two-component pair tests including both orientations passed. For n=9 split direction reversal and center sign, then group surviving lines by direction and transform once per group.

## 2026-12-17T22:51:52Z

The first exact check passed n=9: 1531642 direction transforms, 111599984 tested lines up to sign, 223197630 before sign, minimum integer gap 30953963520. No failures. Preserve this version as verify_strict.cpp and validation_strict.txt. Extend the filter to 8 w_a <= w_b+w_c to check equality cases as well, and add a separate orbit-size computation to audit the cover.

## 2026-12-17T22:52:57Z

Revised equality-inclusive verify.cpp passed, including 113381897 nine-site lines after sign symmetry (226761456 before), 3810 two-component pairs and all 67 larger partitions. The only zero is the one-site case. Created mass.cpp to recompute local automorphism orders by a separate 2n-variable linear system and to sum orbit sizes against the labelled connected recurrence. All integer assertions passed, but the printed multi-digit totals were backwards because decimal conversion both prepended and reversed. Preserve the diagnostic output as mass_reversed.txt, fix the printing and rerun.

## 2026-12-17T22:53:18Z

Corrected mass.txt reports total labelled connected size 4614720466903703224320 out of 4623187014103292723200 at n=9, with exact agreement at every length. For heterogeneous noise, the local completely mixed term is the average of all Weyl conjugates of the endpoint. Every such mixture includes the unshifted endpoint with positive probability, even at noise one. Equality at the endpoint forces a single active singleton in the measurement basis, so the pure Choi component passes that input through a Clifford and conditions only on the other sites.

## 2026-12-17T22:54:13Z

Read the scientific target in the supplied brief again. A pointwise optimization formula for individual fixed noises is also available by maximizing a three-by-three block over graph bases and the three cube-root choices. Created direct.cpp and ran the exact computational-basis audit. It compares the complex Fourier entries (including signs) against direct sums using the integer matrix 9 rho. All entries at n<=4 and 84 selected entries per larger size passed. Next review the final verifier source and rerun the complete reproduction script.

## 2026-12-17T22:54:37Z

Reviewed final verification and Fourier implementation. Added count_filter.cpp to repeat the inclusive filter count without identifying centers under sign reversal, updated the nine-site regression assertion, ensured assertions are enabled in cover.cpp and added an output-file check. Created reproduce.sh. A fresh isolated subdirectory is used for each rebuild. Starting the full rerun.

## 2026-12-17T22:55:39Z

Drafted proof.md through the four-direction filter, Choi reduction and exact integer gap.

## 2026-12-17T22:56:40Z

Completed proof.md with graph reduction, integer formula, equality, heterogeneous inputs, exact pointwise characterization, and iteration assumptions.

## 2026-12-17T22:57:59Z

Fresh rerun completed with matching graph hashes, orbit sizes, direct checks and full verification records. Wrote the graph generation, orbit audit and Fourier sections of certificate.md.

## 2026-12-17T22:58:25Z

Completed certificate.md with disconnected component bounds and integer range audit.

## 2026-12-17T22:59:01Z

Reviewed the proof and certificate text. Fixed a spacing command in (3), made the inclusion of disconnected graphs in the pointwise formula explicit and clarified the equality wording. Checked file references, mathematical delimiters, table values and a separate Python recomputation of all connected counts and orbit sums. Rechecked the supplied input digests. The integer arithmetic bounds were also evaluated numerically.

## 2026-12-17T22:59:23Z

Created the scientific README, digest manifest and local scientific.tar.gz. The archive contains only the two mathematical documents, readme, source and reproduction files, generated graph and group-order records, outputs and their manifest. Verified each archive entry against its local SHA256. No outside material or technical-session correspondence is included. Original exploratory programs, the unsuccessful relaxation and earlier outputs remain separate in the workspace.

## 2026-12-17T22:59:32Z

Final local inventory and seal. INVENTORY.tsv lists all regular files and sizes before writing the inventory and seal. SEAL.sha256 includes that inventory and every prior file, excluding itself. The terminal check verifies every digest and lists the final files. All technical source intake and research occurred inside this isolated directory. This log is an index. The distinct call/output record must be retained separately for full action details.
