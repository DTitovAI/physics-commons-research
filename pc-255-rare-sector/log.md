# PC-255 · Technical work log

The [record](trace.jsonl) includes development and replay entries. Times are recording times in UTC. Later entries for a file supersede earlier entries.

1. Compared the public problem and submission history with the separation for general states and the square-grid gap hypothesis. Consulted the history-state and entanglement literature listed in [Section 8](proof.md). The question used here is the public one.
2. Tested an area-weighted balanced walk with a pair fugacity. A walk with $k$ pairs and $2m-2k$ blanks can attain area $k(2m-k)$. The compensation $mk$ leaves an unwanted intermediate maximum. Switched to a moving head and direct control of terminal weight. The projection used to isolate independent labels was suggested by our PC-3769 work.
3. Separated the constraints into structural admissibility and tree penalties. Checked the time cost $4n+1$ per equal-count cycle. The forest check found 700,995 structural words for $m=7$ and only one component without penalties, with 128 final strings. Tested normalization using rational weights. The wrong-color test changes the kernel dimension from 1 to 1,707 at $m=5$. The two-way check there tests 34,934 edges. Omitting branch normalization would multiply terminal squared mass by $2^m$.
4. Compared the variation estimate in the weighted tree to a trial function on an unequal-count history. The gap proof is analytical. The eigenvalue diagnostic for $KL=16$ gave scaled gaps about 3.986, 1.835, 1.478 and 1.332 for $m=1,2,3,4$ after multiplying by $16 M^4$.
5. The first Lean attempt used an unavailable aggregate library import. Importing the specific modules succeeded. The final source was checked again. Commands and verification scope are in the [README](README.md).
