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
