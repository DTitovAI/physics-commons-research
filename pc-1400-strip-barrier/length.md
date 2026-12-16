# Which length and which energy?

Use the notation of [Theorem 1](proof.md). The following statements address the length issue in the source. They separate the spectral cutoff from the expectation of energy in a state. A reference system or ancilla carries no energy in these tests.

## 1. Exact return under an expectation budget

Suppose a length-$T$ local unitary circuit $V$ carries an input $u$ in the code to a code vector $v$, with peak energy expectation $B$ along this path. Any earlier work registers can be included in the input and output. Allow local gates access to one extra three-state system, as for the finite memory in [Landon-Cardinal and Poulin, Eqs. (2)–(4)](https://arxiv.org/abs/1209.5750).

For any positive integer $m$ there is an exact pure-state path of $m(T+2)+1$ gates with peak at most $B/m$. Use labels ready, finished, running. Before pass $j$, the first two amplitudes are $\sqrt{(m-j+1)/m}\,u$ and $\sqrt{(j-1)/m}\,v$, and the third is zero. Rotate ready into running with sine $1/\sqrt{m-j+1}$. Run each gate of $V$ controlled on running. Now rotate finished and running by the real matrix
\[
 \frac1{\sqrt j}
 \begin{pmatrix}\sqrt{j-1}&1\\-1&\sqrt{j-1}\end{pmatrix}.
\]
This clears running and proves the induction. A permutation restores the initial flag. Cross terms in the system energy vanish by orthogonality of the labels. The output is exact on arbitrary superpositions whenever $V$ maps the code into itself. No preparation of $v$ is required.

For arbitrary channels, draw the starting pass with the same three labels using conditional probability $1/(m-j+1)$. Do nothing to finished systems and run the original channel sequence just on running systems. The original final channel is reproduced exactly. If final energy is $b$, the peak is at most $b+(B-b)/m$ since the output after $j-1$ completed passes has weight $(j-1)/m$. This is an expectation statement. Individual histories can still reach $B$.

Thus with exact return, if any polynomial-length attack exists at all, the peak expectation can be made smaller than any prescribed inverse power using polynomial length, since $B\le O(N)$. With relaxed endpoints the infimum peak at polynomial accuracy coincides with the achievable terminal energy to that accuracy. The two overlap requirements alone do not force $b$ small. With no uniform bound on ancillary dimension or its initial complexity, even swapping the physical spins one at a time with a supplied copy of an orthogonal codeword would suffice as the initial circuit. Supplying such a copy is an extra resource. Neither this observation nor time division proves efficient ground-state preparation with fixed memory.

## 2. Polynomial attacks from a visible strip

There is also a sufficient condition requiring no pre-existing logical circuit. Suppose $O$ is a product of single-spin Hermitian unitaries on $S$ such that $A=POP|_{\mathrm{ran}P}$ has eigenvalues $a,a'$ separated by $\delta>0$. Some such product always has positive separation, since reflections span the Hermitian matrices. Polynomial estimates below require inverse-polynomial separation.

Here is a construction with constant spectral ceiling and an auxiliary register of $O(\log N)$ qubits. A separate construction below uses only a constant register for the expectation test.

**Two sweeps.** Start the register at 0. For each spin in strip order, while still at 0, apply its factor of $O$. Immediately before that spin test all checks whose **first** strip site is there. Immediately after it test all checks whose **last** strip site is there. A test is a unitary transposition of labels 0 and a fresh unique failure label conditional on violation of the check. It acts on boundedly many spins and the register. Use different labels even for two tests of the same check. Denote the circuit by $K$. A failed branch stays where it failed for the rest of the sweep. There is no measurement.

On the 0 branch the early tests are automatic starting in the code. Late checks can be commuted to the end, so the 0 component is $A$. For $K^\dagger$ the roles interchange and the compression is again $A$. In either direction starting at 0 in the code, all earlier completed checks hold on the moving branch, future untouched checks hold, and only those split by the current cut or meeting the active site can be violated. A stopped branch can also have the failure at its stopping site. Thus every branch, and their superposition, has spectral support at energy $O(1)$, though the possible locations can vary with the branch.

**Keeping this property over repetitions.** Let $E=|0\rangle\otimes\mathrm{ran}P$ and use one extra direction qubit. On its two sides use respectively the subspaces $M_0=E+K^\dagger E$ and $M_1=E+KE$. Then $KM_0=M_1$ and the projection onto label 0 maps both into $E$. The swap
\[
 U=\begin{pmatrix}0&K^\dagger\\ K&0\end{pmatrix}
\]
preserves the resulting direct sum. So does $Z=2\Pi_0-1$ where $\Pi_0$ projects onto register 0 on both sides. Exponentiate $U$ by conjugating a direction rotation by $\operatorname{diag}(1,K)$. Every intermediate sweep is safe. A partial forward sweep on $K^\dagger E$ cancels a suffix of the inverse sweep and leaves a partial inverse sweep on $E$. The reverse statement holds on $KE$. The direction rotation acts just on the label. This argument controls the exact circuit, including any simulation errors.

The generator $(U+ZUZ)/2$ is block diagonal with respect to $\Pi_0$. On the two copies of $E$ it is $X\otimes A$, with $X$ the direction flip. Start the direction in its positive eigenstate and the memory in the equal superposition of eigenvectors at $a,a'$. At time $t=\pi/\delta$ the ideal evolution produces the orthogonal code vector. The product
\[
       (e^{itU/(2m)} Z e^{itU/(2m)} Z)^m
\]
has operator norm error at most $t^2/(4m)$ by the integrated two-generator commutator bound (integrate the difference of the two derivatives, using $\|[U,ZUZ]\|\le2$, then telescope). Taking $m\ge 4t^2$ suffices for the two source overlap thresholds. All gates together cost $O(N(1+\delta^{-2}))$ local operations with register access. The ceiling applies even on the error component. This construction does not demand a Pauli path, support matching, or a stabilizer Hamiltonian.

**Fixed-memory version for expected energy.** Drop the sweep and take $U=O$ on the physical system, $Z=2P-1$. The same product formula now compresses to $A$ on the code. A constant-size register suffices for the exact rotations and reflections. For a product of commuting tests $P_a$, a conditional $SU(2)$ rotation of a clean flag can be implemented by a balanced commutator tree. Each $SU(2)$ matrix is a commutator. Diagonalize it and use the commutator of a diagonal square root with the determinant-one swap that inverts that root. Recursively control the two factors on opposite halves of the tests. Commuting tests give the required truth table on every joint eigenspace, and the cost is $O(N^2)$ after padding. Use $-1$ on the flag for the phase on $P$, up to an irrelevant global sign. For $e^{isO}$, accumulate the parity of negative local reflections in a bit, rotate by the corresponding phase and uncompute. Choose $m$ polynomially large to make terminal vector error $\epsilon$, and hence terminal energy at most $\|H\|\epsilon^2$. Time division in Section 1 (or its coherent construction keeping the terminal energy term) achieves any inverse-power peak expectation with fixed memory in polynomial time if $\delta^{-1}$ is polynomial.

## 3. Limits

[Gharibian and Rudolph, Lemma 1.7 and Theorem 1.8](https://arxiv.org/abs/2206.05243) give general approximate low-expectation paths at potentially exponential length. Theorem 1 here uses exact endpoints and controls entire syndrome support. Section 2 gives an explicit length criterion. A nonzero strip compression does not imply it is well-conditioned. For instance a product direction can have exponentially small overlap in a poor local basis. No lower bound on the *best* strip separation for arbitrary non-stabilizer codes is assumed. Establishing a polynomial path with fixed memory under the original relaxed endpoint test for all such codes remains open here.
