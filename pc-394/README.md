# Microscopic transitions and power near Carnot efficiency

For a stationary classical heat engine, how many ways must each block be able to absorb heat if its power per constituent stays positive as efficiency tends to the Carnot limit?

The [proof](proof.md) gives upper and lower bounds of the same order in three independent parameters. Each group of $k$ constituents has an outgoing microscopic rate budget $\Gamma$ and at most $d$ heat-absorbing transitions per microscopic state. For fixed bath temperatures, $8\le d\le2^k-1$ and small efficiency deficit $\delta$, the maximal power per constituent has order $(\Gamma/k)\log d\,\min(1,\delta\log d)$. At fixed $\Gamma$, even a polynomial number of choices per state gives vanishing power density as $k$ grows. An explicit engine with exponentially many choices sustains finite power at deficit $1/k$.

Run the finite checks with a standard Python installation.

~~~sh
python3 -I verify.py
~~~

The [verification record](verification.json) includes 3,200 moment tests, 64 stationary systems solved in rational arithmetic, and the limiting example. The tests check examples of the analytic proof. The proof establishes the result for all of the specified systems. The registered numerical benchmark and experimental realization remain open for this work. [Physics Commons PC-394](https://openrsi.foundation/openrsi-physics/#commons/p/PC-394)
