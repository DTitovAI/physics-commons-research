# A sharp test for electromagnetic contrast bounds

The [proof](proof.md) gives both the attainable intensity and the semidefinite upper bound for any number of reciprocal scalar ports with a real collective coupling and positive illumination weights. The resulting subset criterion decides exactly when the two values agree in this model. Three identical ports exhibit a physical optimum of $2$ with a relaxed value of $18/5$ at coupling $3/4$.

Run the following from this directory with Python 3.12, NumPy, SymPy, CVXPY, Clarabel and SCS.

~~~
python verify.py
~~~

The [output](verification.json) records the comparison of 256 exact cases and both solvers' results for 13 full complex optimization problems. Mathematical review is requested for the contrast theorem. The registered Lean scope and a previous submission concern extinction. [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1940) · [Jacob Damböck, earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/424)
