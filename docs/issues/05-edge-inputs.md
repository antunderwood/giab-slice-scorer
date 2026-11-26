Part of: docs/spec.md
Blocked by: docs/issues/01-*.md
Labels: bio:ticket

# 05. Edge inputs (core)

Scope agreed with the human 2026-11-26: bgzip VCF inputs (no index required: the human first chose to require a `.tbi`, then dropped it after hap.py was shown to work without one on the fixtures; the mount mutant survived every test), an empty query VCF, a type with no variants in the region (counts as is, undefined rates reported as `NA`, no error), and rejecting symbolic ALT records in the truth. The observe-and-sign-off cases moved to ticket 09.

**Independent check:** hand-written edge fixtures with hand-worked expected results (README in `tests/test-files/`).

**Test that fails first:** empty-query and no-variant-type fixtures currently raise `HappyError`; bgzip inputs: observed to work already, so the test pins it.

**Test boundary:** `compare()` (Docker, one run per edge input) and `parse_summary` (fast, tiny CSVs) for the NA cases.

**Done when:** each edge fixture gives the expected, documented result; `summary.tsv` writes `NA` for undefined rates.

## Work notes (2026-11-26)

- Expected values for the edge fixtures hand-worked and signed off by the human (tests/test-files/README.md, Edge inputs). hap.py agreed on all of them.
- Observed hap.py behaviour: for an empty query it reports precision 0.0 and an empty F1 (we report NA); for SNV-only data it omits the INDEL row (we report zero counts, NA rates; an error only if no PASS row exists at all). Defined rates are still cross-checked against hap.py within 1e-6; undefined ones are not.
- bgzip inputs work in hap.py with no index; the `.tbi` requirement was dropped after a mutant (no mount) survived. If a future feature uses `-R` or `--location`, require the index then.
- Symbolic ALT records in the truth are rejected with `HappyError` (file, ALT, contig:POS), because pysam gives them an INFO/END stop that would widen the window.
- Replaced two ticket 01 tests (missing type row is an error, zero denominator is an error) because the human signed off the new rule (NA, no error).
- Docker tests now take about 48 s for 5 runs; the fast loop stays under 1 s.
- Remaining cases moved to ticket 09.
- Review follow-ups (three axes): F1 rule changed by the human to 0 when exactly one rate is NA (NA only when both), so the signed-off empty-query F1 changed from NA to 0 and the README table was updated and re-signed. Added signed-off fixtures: all-FP (hap.py leaves F1 empty when recall = precision = 0; observed, and the parser used to raise on it) and an indel FP with no indel truth (hap.py keeps the INDEL row when the query has an in-region record; observed). The undefined-rate cross-check now requires hap.py to say NaN or 0.0; a type that has rows but no PASS row is an error; truncated rows raise `HappyError`; INFO/END on a plain truth record is rejected (any counted record whose stop differs from POS + len(REF)); a warning is logged when no type has assessed query calls.

