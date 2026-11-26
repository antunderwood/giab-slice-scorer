Part of: docs/spec.md
Blocked by: docs/issues/01-*.md
Labels: bio:ticket

# 05. Edge inputs

Support bgzip with tabix index, empty query VCF, and a region with no records (explicit result instead of division by zero).

**Independent check:** Hand-written edge fixtures with expected results.

**Test that fails first:** Empty-query fixture currently crashes or yields NaN silently.

**Done when:** Each edge fixture gives the expected, documented result.

## Added from ticket 01 review

Extra edge cases to cover: multi-allelic 1/2, phased 0|1, missing GT ./., 0/0 query records, duplicate records, spanning `*` alleles, complex records (REF and ALT both longer than 1), multi-sample query VCF (hap.py probably uses the first sample, unverified), non-PASS truth records, bgzip inputs need their `.tbi` mounted, a type with no variants (currently raises HappyError, see `_row`).
- Verify with a fixture how hap.py treats truth records with FILTER '.', since the evaluation window includes them (ticket 02).
- Pin hap.py's treatment of variants straddling a `-f` region edge with fixtures: SNV at POS 250 (inside), 251 (outside), a truth deletion crossing 250; hand-work, observe, get sign-off, record the rule in ADR 0003 (deferred from ticket 02).
- Reject or warn on symbolic ALT or INFO/END records in the truth (they widen the evaluation window).
