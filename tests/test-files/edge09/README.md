# edge09 fixtures (ticket 09)

Synthetic truth and query pairs on the synthetic 300 bp chr20 reference (not GRCh38), one directory per case, built by
`tests/make_edge09_files.py`. Case table, reasoning and hap.py observations: `docs/scoping/2026-11-27-ticket-09-proposal.md`.

- `expected_hand.tsv`: hand-worked hap.py counts per case, written before any hap.py run (round 1) or from round 1
  results (cases 8b, 8c, 9b; weaker). Used as the expected values for the cases where hap.py agreed.
- `expected_signed_overrides.tsv`: the observed hap.py values, signed off by the human on 2026-11-27 as the expected
  values for the disagreeing cases that still run: 1b (a partial hetalt match is a plain FP), 2 (the query record is
  split into primitives so SNP QUERY.TOTAL is 3) and the round 3 cases c12a and c12b (the query's two-deletion and
  deletion plus insertion hetalt records are split into two primitives, so INDEL QUERY.TOTAL is 2 while the truth stays
  one record). These rows replace the hand rows for those cases.
- The other four disagreeing cases (5b half-calls, 7a and 7b duplicates, 8 `*` allele) are now rejected before hap.py
  runs, as are 8c (`*` in the truth) and the multi-sample query cases 9 and 9b. Tests expect a `HappyError`.
- Under the exact rule 1 (REF span overlaps the region, at least one called non-reference allele, counted once, SNP when
  every called ALT has REF's length else INDEL), the independent count of each case equals the signed-off
  TRUTH.TOTAL per type.

## Round 3 (c12a to c12d, added 2026-11-27 after the ticket 09 review)

The commonest real multi-allelic class (1/2 with two indel alleles: 21 of the 23 multi-allelic region records in the real
slice), an unphased 1/1 indel, and a deletion with only its anchor base inside the region end. Hand values were written
before any hap.py run (`expected_hand.tsv` rows for these cases, sha256 prefix a56e416e95821bf9 at 11:45:47 UTC).
Observed: both hetalt truth records count once as INDEL and the exact rule 1 passes; the query hetalt records are
decomposed (c12a, c12b disagree with the hand values on the query side only); c12c and c12d agree, so a deletion whose
only base inside the region is its anchor is assessed (REF-span overlap).

## Historical columns

The `rule1_snp`, `rule1_indel`, `rule1_other` and `rule1_outcome` columns of `expected_hand.tsv` are the hand-worked
outcomes under the pre-ticket-09 bounds rule (start-in-region, an `other` class). They are kept as written and are not
used by any test; the current rule 1 is in `docs/spec.md`.
