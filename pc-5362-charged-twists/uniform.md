# 6. A uniform square tail for separated shapes

Use the assumptions of [Section 2](proof.md), including the hypothetical gap. Fix \(q<\infty\). Let \(U,V\) be contractions on at most \(q\) cells respectively in \((-\infty,0]\) and \([0,\infty)\). Then
\[
 \lim_{R\to\infty}\ 
 \sup_{U,V}
 \left(\sum_{s\ge R}|\omega(U^\circ \tau_s(V^\circ))|^2\right)^{1/2}=0. \tag{6}
\]
Shape diameters need not be bounded. This is stronger than taking the limit separately for each pair in (2). We detail the proof to specify the order of limits.

### Ground-state dynamics

Write \(\alpha_t\) for dynamics and \(K\ge0\) for its generator in the ground-state representation with \(K\Omega=0\) and \(\alpha_t(A)\Omega=e^{itK}A\Omega\). The range of the local algebra on \(\Omega\) is a core. Indeed each \(d\)-fold commutator of a \(q\)-site observable with the interaction has absolute expansion norm at most
\[
 \|A\|(2J)^d\prod_{j=0}^{d-1}(q+j p).
\]
At step \(j\) the current support has at most \(q+j p\) sites. For sufficiently small fixed \(|t|\) this gives the norm-convergent series, also after one more commutator. Truncating each sum to finitely many terms approximates the evolved vector in graph norm by local vectors. The time interval of convergence can be taken independent of \(q\), for instance \(|t|<1/(4pJ)\) when \(J>0\). The graph closure of the local domain is therefore invariant under every time by iteration. For clarity, a dense invariant graph-closed subdomain is a core here: integrate the orbit of a vector in it against \(e^{-t}\) for positive times in graph norm. The resolvent \((1-iK)^{-1}\) of that vector belongs to the subdomain. Resolvent continuity from Hilbert norm to graph norm then gives the whole domain. The same expansion constructs the thermodynamic dynamics on local operators by finite-volume limits and iteration.

Thus the local inequality extends and the spectrum on \(\Omega^\perp\) is contained in \([\gamma,\infty)\). Also \(\|K(U^\circ)^*\Omega\|\le2qJ\) uniformly. The inequality could equally be read directly as a form bound on the core.

### Band selection

For \(M>\gamma\) choose a real smooth function \(f\) of compact support in \((0,\infty)\) with \(0\le f\le1\), equal to one on \([\gamma,M]\). Write \(f(E)=\int g(t)e^{itE}dt\). Replacing
\[
 c(s)=\langle (U^\circ)^*\Omega,\tau_s(V^\circ)\Omega\rangle
\]
by the sequence with \(f(K)\) inserted between the vectors costs at most \(\sqrt{K_q}\,2qJ/M\) in \(\ell^2(\mathbb Z)\), by (1) applied to the synthesis map for \(V^\circ\) and the energy bound for the first vector. The inserted sequence equals
\[
 \int_{\mathbb R} g(t)\,\omega([U,\alpha_t(\tau_s V)])\,dt . \tag{7}
\]
The reverse ordering contributes zero because it samples \(f(-K)=0\) by stationarity. At each time the two centered ordered expectations in the commutator have \(\ell^2\) norm at most \(2\sqrt{K_q}\) each, by (1), unitarity and stationarity. Thus the cost of restricting (7) to \(|t|\le T\) is at most \(4\sqrt{K_q}\int_{|t|>T}|g(t)|dt\), independently of the shapes.

### Fixed times

For completeness let
\(m_{xy}=\sum_{X\ni x,y}\|h_X\|\), including \(x=y\).
This nonnegative translation-invariant matrix is convolution by a sequence of \(\ell^1\) norm at most \(pJ\). For \(|t|\le T\) the norm of the commutator in (7) is bounded by
\[
 2\sum_{x\in\operatorname{supp}U,\,y\in\operatorname{supp}V}
 \left[e^{2T m}\right]_{x,y+s}.
\]
Here is a direct derivation. For fixed \(B\) define \(C_B(Y,t)\) as the supremum of \(\|[\alpha_t(A),B]\|\) over contractions on \(Y\). Differentiate the commutator in finite volume. In the Jacobi identity the commutator with the sum of evolved terms meeting \(Y\) generates an isometric conjugation. The remaining inhomogeneous terms give the bound
\[
 C_B(Y,t)\le C_B(Y,0)+2\sum_{X\cap Y\ne\emptyset}\|h_X\|
 \int_0^{|t|} C_B(X,\operatorname{sgn}(t)u)\,du .
\]
Iteration gives paths of overlapping interactions. Choosing a witness site for every overlap and at each end only overcounts the positive weights, producing the matrix series. The remainder tends to zero by the bounded row sum. Pass to the thermodynamic limit.

The exponential kernel is in \(\ell^1\) at every fixed \(T\). Since \(y-x\ge0\), summing the last norm bound over \(s\ge R\) costs at most \(2q^2\) times the absolute kernel tail at distance at least \(R\). This tends to zero uniformly, hence so does the square tail of the truncated integral. First choose \(M\), next \(T\), then \(R\). This proves (6) without a rate depending on the ratio of the gap to the interaction strength.
