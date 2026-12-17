# Supplement to the nine-input Strange-state converse

The [proof](proof.md) gives the optimal loss 1/258 for nonrouting pure
stabilizer terms. [check.txt](check.txt) records the upper-bound calculation,
and [witness.txt](witness.txt) records the explicit saturating protocol.

The enclosing directory contains the original proof and certificate.
Run both reproduction scripts from there.

    ./reproduce.sh
    ./margin/reproduce.sh

The second script checks the original scientific files and can run
without regenerating the graph catalogue. To check the supplementary
files from the enclosing directory run the following command.

    shasum -a 256 -c margin/scientific.sha256
