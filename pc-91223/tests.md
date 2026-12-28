# Reproduction

Use Python 3.9 or newer with the standard library. Run **python3 -IB check.py** and **python3 -IB stress.py** here. Keep assertions enabled.

## Part of the proof

[check.py](check.py) implements §§2, 5 and 7 of [the proof](proof.md). It uses fractions, integer square roots with outward bounds, and no data files. It checks the purity bootstrap and the derivative of the polar envelope. For each coordinate in order $e,d,L$ it computes two curvature majorants. They are $(73,103,45)$ for the contradiction and $(177,256,38)$ for the auxiliary overlap cost. The recursive certificate accepts 2,649 boxes by strict inequalities, excludes 62 boxes by $e>d$ and uses 4,576 distinct vertices. Compare the [exact output](check_output.txt). Each accepted box includes its interpolation allowance. Vertex sampling by itself would not suffice.

## Additional checks

[stress.py](stress.py) uses floating-point arithmetic for separate diagnostics. Among 4,000 random pairs, 691 in the target band exercise the determinant expansion, residual norm and overlap inequalities on complex inputs. Omitting the determinant defect changes the overlap identity by more than $10^{-4}$ in 690 cases. These pairs are local tests and need not complete to feasible bases. The program checks all 72 distances in the known basis, then mixes two of its vectors to preserve orthogonality and break equality. The [diagnostic output](stress_output.txt) can depend on floating-point details.

There is no official automatic verdict. The sharp cyclic bound uses only the analytic proof in §8.
