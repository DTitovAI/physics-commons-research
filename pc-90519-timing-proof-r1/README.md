# PC-90519 · Certified transfer times

Start with [the theorem and algorithms](proof.md). [Review notes](review.md) credit prior decision, timing and complexity bounds. The contribution under review is the alternative sine-weight proof and the direct subdivision procedure. [Log](log.md) and [technical selection](trace.jsonl) document development.

Run `python3 -B check.py` with the Python 3.9+ standard library, assertions enabled. Compare with [recorded output](checks.txt). From this directory `shasum -a 256 -c SHA256SUMS` checks the files.

The script tests the rational feasibility construction on four paths. Their ordered eigenvalues are $(1,-1)$, $(\sqrt2,0,-\sqrt2)$, $((1+\sqrt5)/2,(\sqrt5-1)/2,(1-\sqrt5)/2,(-1-\sqrt5)/2)$, and $(\sqrt3,1,0,-1,-\sqrt3)$. This certifies $D=1,2,2,2$ respectively. The code uses absolute gaps from the largest eigenvalue because reversing a sign leaves both target turns unchanged. For the later test the offset is the previous time plus one in grid units. The square roots and $\pi$ are enclosed with integer and rational operations. For a chosen first winding, the first row of (4) restricts the possible grid indices to an integer interval. Scan just those intervals and check the other rows by exact remainders. The certified lower bounds follow from the proof with $\pi<22/7$.

An extra path eigenbasis evaluation, the two grouped-mean diagnostics and the rectangular bisection example use floating point. For the latter the output phase is checked independently by rational bounds. The negative eight-site test uses exact arithmetic. The script illustrates these cases only. The general decision and timing algorithms, including precision requirements, are specified in the proof. No general-purpose computer algebra system or integer solver is included.

## Product example with three independent frequencies

For opposite corners of the Cartesian product $P_3\square P_4$, the adjacency matrix is a tensor sum. Product eigenvectors have relative endpoint signs equal to the product of the two path signs. By the spectra above, the twelve absolute differences from the largest eigenvalue are
$$
 a\sqrt2+b+c\sqrt5,\qquad a=0,1,2,\quad b,c=0,1,
$$
with desired signs $(-1)^{a+b}$. These are distinct by rational independence of $1,\sqrt2,\sqrt5$. For $\varepsilon=1/1024$ one can use $D=4$ since the field is contained in $\mathbb Q(\sqrt2,\sqrt5)$. At $t=69158406633/2097152$ the script bounds the gap times $t$ minus $\pi(14845a+10497b+23472c)$ in absolute value by $9/500$ using integer square roots and Machin's identity. The parity is correct. The real part after alignment is at least $1-(9/500)^2/2$, giving probability above 0.99967. This check uses supplied windings, not a timing benchmark.
