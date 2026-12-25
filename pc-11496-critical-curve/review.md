# Internal mathematical checks

## Scope and failure tests

* The previous series encoded any real number with converging lower and upper bounds as a unique root. Such an encoding leaves the original evaluation problem in the bounds themselves. Equation (2) now displays the running bounds directly. The contribution is a certified stopping rule. The requested closed equation remains open.
* The input is the critical Poisson mean on the symmetric line at unit jump rate. The auxiliary full finite sampler has a different start. The density theorem is what justifies its use for this question.
* A sequence of increasingly accurate densities with unknown errors would leave a stopping problem. The upper certificate (3) is valid for **each** size and tilt. The lower one costs a separator. The convergence theorem and upper tail are used only to show the bracket can be closed. A fixed tilt for all tolerances has no such guarantee.
* For two sites the determinant ratio after splitting is 4/3. Replacing it by its reciprocal fails even on the total event. The finite tests also check every atom, not just the total mass.
* At sleep probability zero the law is empty. At one the full start immediately freezes. Taking the all-immediate-sleep event avoids extending the matrix inverse through a possibly singular endpoint. For interior real arguments one can bound the rational functions by interval refinement because the determinant does not vanish. No test of equality of real numbers is required.
* At rate 3 the small tilt grid used in the example gives no upper certificate strictly below 1. This is consistent with the theorem, which needs arbitrarily large blocks. No small-size numerical record is asserted.

## Dependencies and reproduction

Check the stated determinant inequality in Shmalo's preprint and the identification of the finite stationary sampler and fixed-deviation exponent in the references in the proof. These are external mathematical inputs. The new bracket uses only interval laws. Recent related work on bulk windows and thresholds defined by other dynamics is distinguished in the submission.

Run python3 -I -B check.py from this directory. The program eliminates transient states using rational arithmetic and tests the no-exit value against the composition sum in Shmalo's Proposition 1.2, with N=n+1 and t=1/(2 lambda). The two legal orders are leftmost and rightmost. The tests cover five positive rates and lengths 1 through 4. They do not validate an infinite limit or establish priority.
