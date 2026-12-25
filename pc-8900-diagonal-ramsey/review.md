# Scope and internal checks

## What has to be shown

The question is the growth order for arbitrary complex operator systems with both ranks equal to k. Section 1 applies to arbitrary complex spaces. Section 2 uses self-adjointness and the identity after compression. Section 3 supplies bounds for every k including the endpoint k=1. One cannot take a space of dimension just below k squared as an upper-bound assumption. Section 1 is what removes this restriction. The proposed asymptotic constant goes beyond the requested exponent. The exact values for general k are outside the conclusion.

## Independent route to the compression estimate

Here is another way to recover the sensitive step, keeping the notation of Section 1. Work in a fixed pivot chart of rank r. Use the same pivot rows and columns to define a holomorphic map $J_{X,Y}:M_k\to V$ by reading only the pivot coordinates and inverting the pivot minor in the span of the pivot basis vectors. Then $LJ$ is the identity on the image of $L=L_{X,Y}$. At any point in the chart and any $A\in\ker L$, varying just $Y$ in (1) gives
$$
  \operatorname{tr}(A X C\,\delta Y)=0
$$
for all variations, hence $A X C=0$. Varying $X$ gives $C Y A=0$.

At the base point write $x=X_0 C_0 d$ and $J_0=J_{X_0,Y_0}$. Fix $A\in K$. Move $X(t)=X_0+t v b$, keeping $Y=Y_0$, and set $A(t)=A-J_{X(t),Y_0}(Y_0AX(t))$. This belongs to the moving kernel and has derivative $-J_0((Y_0Av)b)$. Differentiating $A(t)X(t)C(t)d=0$ yields
$$
  A Bv=J_0((Y_0 A v)b)x,\qquad Bv=v+X_0 C_x(v)d.
$$
Here $B$ is independent of $A$ and differs from the identity by rank at most $k-1$. The right side is in the fixed subspace $R=\{J_0(zb)x:z\in\ker C_0\}$ of dimension at most $k-1$. Thus the subspace $\operatorname{im}B\cap R^\perp$ also works. This second derivation uses only first derivatives.

## Failure tests

* Allowing independent frames matters. Transposition alone would make a skew matrix invisible in quadratic forms. Adjoint frames are justified in the full-rank case by a complex polynomial uniqueness argument in real coordinates. The other case constructs a single orthogonal compression, without identifying independent frames with an orthogonal projection.
* For the exact tests in check.py, the space consists of scalars and matrix units meeting the first k−2 rows or columns. Its two-sided compression has dimension at most $2k(k-2)-(k-2)^2+1=k^2-3$, since the row and column families lie in the sum of two strips. The tested frames attain this bound. The identity and the strip units give pivots. The nonpivot entry (p,q) of the trace annihilator is fixed at one, and (q,q) enforces the trace equation. The frame X includes a tail so the tested pairs need not be adjoints. There are 652 nonzero leading terms in 17,304 mixed coefficient checks. Deleting all correction terms fails on these inputs.
* Rotation test: for a two by two matrix with diagonal zero and both off-diagonal entries one, and $h=0$, the objective is 2 and the summed derivative is −4. An earlier note counted the ordered entries twice. The proof and exact finite-difference tests use −2 times the full objective.
* The strict dimension inequality for the variational argument is deliberate. The proof does not extrapolate it to an equality case. The lower construction uses projections summing to the identity, excluding a scalar compression with all compressed projections zero.

The tests are internal consistency checks, not certification by an outside reviewer. Prior work and attribution are discussed at the end of proof.md.
