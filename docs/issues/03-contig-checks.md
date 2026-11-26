Part of: docs/spec.md
Blocked by: docs/issues/01-*.md
Labels: bio:ticket

# 03. Fail fast on contig mismatches

Before running hap.py, error clearly if contig names or lengths differ between truth, query, BED and FASTA, or if truth and query share no contig (`1` vs `chr1`).

**Independent check:** Hand-written failing fixtures, each with the expected error message.

**Test that fails first:** A mismatched-name fixture currently reaches hap.py and returns zero matches; the test expects an error.

**Done when:** Each failing fixture raises the expected error before any container starts.

## Added from ticket 01 review

Also record how a chr/no-chr mismatch behaves in hap.py today (error, or everything FN/UNK) before adding the check.
- `derive_region` drops silently: truth contigs with no BED interval, BED contigs absent from truth, and query contigs outside the region (they become UNK). Log or warn about each, and cover 'truth contig with no BED interval' in the acceptance tests.
