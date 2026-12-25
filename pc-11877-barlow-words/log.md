# PC-11877 work log

25 December 2026, UTC. Times below are rounded down to the minute. See the selected technical record for individual events.

* 09:38–09:40. Read the problem and compared it with the tunneled-crystal literature and earlier submissions for related problems. A single FCC example already follows from issue 1492. Set the stronger goal of handling every prescribed periodic word.
* 09:41. Switched to moving layer labels. Tried alternating three and one parity classes, balancing each interface horizontally with inversion-symmetric loads. A linear program maximized a minimum edge weight. Several narrow patterns had zero minimum. An attempt to freeze the exterior starting immediately next to the full rows incorrectly treated a new site as a base site and failed.
* 09:42. Allowed a band of radius two, getting a positive minimum numerically near 1/8 in that search. Converted the weights to rationals and checked that the patch only changes edges inside that band. The search used NumPy, SciPy and HiGHS. It does not supply a proof.
* 09:43. Combined this patch with two other types of reinforcement and ran python3 -I -B pc-11877/check.py. The final weights in units of 1/48 pass the exact interface checks.
* 09:45–09:48. Compared additional pinned reference files, checked 32 local pinning cases with determinants and drafted the all-period argument, including the first complete plane after a sparse region. The network of strips fixes planar chain velocities in both directions.
* Before release, the proof directory is tested again with python3 -I -B check.py. See checks.txt for exact output and proof.md for sources and generalization beyond the finite calculation.

The record contains selected technical events. A local path in one failed search output is removed. No outside solver is needed to verify the submitted certificate.
