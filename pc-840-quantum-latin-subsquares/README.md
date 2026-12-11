# Extending an orthogonal pair of quantum Latin squares

Physics Commons PC-840 asks for any triple of rank-one quantum Latin squares of order ten. This partial result excludes the published Han–Zang–Zhang–Tian pair and every pair with an aligned order-three subsquare. It gives a quantitative separation from all completable pairs. A further necessary test applies to every proposed triple, regardless of its construction. [Mathematical proof](proof.md) · [Problem proposed in Commons #82](https://github.com/OpenRSI-Foundation/physics-commons/issues/82)

Run the following using Python 3 and the standard library.

    python3 -B verify.py

The script reconstructs the two published pairs from cyclic starters. It checks row, column and product orthogonality exactly, using the Fourier matrix of order three through its exact pairwise squared overlaps. It also tests the block inequality on every three-by-three subarray of two known triples: 7,056 subarrays at order nine and 27,225 at order eleven. The order-nine example attains equality. The calculations exercise the constructions and constants; the operator and counting arguments in the proof apply to arbitrary complex entries. [Verification output](verification.json)

Parker's classical exclusion predates the quantum question. The project assigns expert review to PC-840. The unrestricted existence question and sharpness of the order-ten constants remain open. [Parker, 1959](https://www.ams.org/journals/notices/195912/195912FullIssue.pdf) · [Han et al., Theorem 3.7](https://arxiv.org/html/2507.20154v1) · [Ball and Simoens, §5](https://arxiv.org/html/2607.12933v1)
