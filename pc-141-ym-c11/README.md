# PC-141 · YM-C11 · Verification guide

The [argument](plaquette.md) gives a partial two-sided enclosure in the normalization of [YM-C11](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C11). The proof applies at Wilson coupling 6 and does not establish the requested width of one thousandth.

Use an unmodified Python 3.9 or newer with assertions enabled, in this directory.

    python3 -B verify.py

The [recorded output](checks.txt) covers the incidence count, polynomial certificates, character tail and scalar bounds. [geometry.py](geometry.py) constructs unoriented link pairs, [characters.py](characters.py) computes tensor multiplicities and [enclosure.py](enclosure.py) performs exact polynomial operations and Bernstein subdivision. The three scripts are used by [verify.py](verify.py). The calculations do not require a numerical optimization package. No random samples enter the proof.

## Internal checks and limitations

* Varying a pair on the same directed boundary gives the square of the sum of their infinitesimal rotations. Varying the two outgoing paths of a shared face gives the square of their difference. Their mixed contributions have opposite signs. Adjacent pairs at corners and pairs within shifted copies use absolute bounds. Counting them as if all frames aligned would be unjustified.
* The singlet projection is placed on all four edges of a spatial face. The plaquette vector in the image after multiplication has Haar squared norm 1/18. The four fundamental or conjugate coefficients all enter. Replacing the factor by a single kinetic eigenvalue would invalidate the lower proof.
* An additional internal computation cleared denominators before forming the polynomial and repeated the tensor Bernstein test using integer arithmetic. It recovered the same degrees and subdivision counts. The archived script is the reference implementation. A deliberately reduced upper target 0.690 fails for these particular coefficients.
* Section 6 gives two test laws for a relaxation and identifies what is lost by compressing joint spatial data. Neither law is claimed to arise from a lattice gauge field with this action.
* This is not an independent review. There is no project checker for PC-141. The finite arithmetic does not verify the analytical identities or the claim of priority. Mathematical review is requested.

See [research log](log.md) and [technical verification record](trace.jsonl).

