# Reproduction record

The machine-readable replay.jsonl contains actual commands, UTC timestamps, exit codes and outputs of the checks run on 7 December 2026. The working directory is the parent of this folder. Interpreter and local directory names have been made portable. The source, mathematical derivation and work log are in the parent directory. This selected technical record is not a complete session export. No private conversations or account data are included.

$CHECKER is the separate checkout of Walter Lehn's checker pinned in README.md. regeneration.jsonl records a second build of all twelve upper-bound boxes in an empty directory. $MATERIALS points to the parent of this folder. regenerated.log compares the new uncompressed SHA-256 values with those of the proof files. Its columns are the name, SHA-256 of the uncompressed JSON and a Boolean equality flag. The verifier and the audit read the data directly and do not depend on the search environment.
