# PC-180 · Connected seven-point nonplanar MHV geometry

The 24 oriented chambers in the submission form one facet-connected geometry with all 15 exact collinear factors. Their normalized real order complex is a shellable PL 4-ball. An independent determinant proves that all 24 rational chamber functions are linearly independent over constants.

- [Proof, explicit orders and literature](proof.md)
- [Submitted chamber orders](submission/chambers.json), [registered verdict](check_output.txt) and [redacted trajectory](trajectory.jsonl)
- [Shelling order](shelling.json) and [standalone exact verification](verify_geometry.py)

Run `python3 verify_geometry.py` here with Python 3.10 or later. It requires only the standard library and checks the certificate without a numerical optimizer. Run the original PC-180 checker with the submission directory for the bulk form and all 15 residues. [Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-180)

Original research materials by Denis Titov, CC BY 4.0.
