# Reproduction

Run from this folder with standard-library Python 3 and assertions enabled.

~~~sh
python3 -IB check.py
python3 -IB stress.py
python3 -IB profile.py
~~~

* [check.py](check.py) computes the free Lie coordinate matrices by shuffling and independently evaluates brackets on a four-spin chain in a Pauli basis. The ten nonzero integer determinants are in [the output](check_output.txt).
* [stress.py](stress.py) checks the 829-piece positive identity, all 62 nonconstant tensor coefficients, a nonsingular 14-column differential and the contraction bounds in [the certificate](constructive.md). The last two tests use direct rational quadrature on 32 paths and recompute each column from six perturbed words by exact polynomial interpolation. For a polynomial of degree at most five the centered difference quotient is quadratic in the squared step. Its weights at steps $1/4,2/4,3/4$ extrapolated to zero are $3/2,-3/5,1/10$. The script also checks the forward cycles, the area brackets on 48 fragmented paths and the interpolation matrix. See [output](stress_output.txt).
* [profile.py](profile.py) uses rational polynomial integration on the two halves in §8. The displayed decimal values for a uniform bulk are illustrative. The strict bound for the four densities follows from the final rational comparison. The nearby choice $h=0.685296$ has the wrong sign for the square moment. See [output](profile_output.txt).

The scripts check finite identities and a witness. They do not numerically solve the finite optimization programs, or certify the argument taking limits. No automated verdict on the asymptotic question is claimed. See [SHA256SUMS](SHA256SUMS) for the file digests.
