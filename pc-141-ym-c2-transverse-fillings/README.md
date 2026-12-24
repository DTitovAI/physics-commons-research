# PC-141 · YM-C2 · Local mathematical record

[Statement and result](proof.md) · [Internal audit](audit.md) · [Technical history](log.md)

For SU(2) rectangles in three dimensions the first argument gives the cutoff $\beta_W^{2/7}$ in the logarithmic perimeter bound. A different argument gives an area exponent under three finite inequalities. The inequalities are not verified here at weak coupling. The block remains open.

1. [Pinned-cell comparison](1-cell.md)
2. [Surface costs and tail bound](2-tails.md)
3. [Uniform Wilson rectangle and holonomy estimates](3-loops.md)
4. [Odd flux, ordinary partition ratios and the conditional area bound](4-flux.md)

The estimates are mathematical arguments. Python 3.9 or newer and its standard library suffice to rerun the finite diagnostics in this directory. Keep assertions enabled.

~~~text
python3 -I -B geometry.py
python3 -I -B certificate.py
python3 -I -B walk.py
python3 -I -B charge.py
~~~

See [outputs](check_output.txt) for the local runs. The [audit](audit.md) explains which steps the checks exercise and where they provide no verification.
