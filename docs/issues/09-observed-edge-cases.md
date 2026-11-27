Part of: docs/spec.md
Blocked by: docs/issues/05-*.md, docs/issues/04-*.md
Labels: bio:ticket, bio:needs-human

# 09. Observed edge cases (hand-work, observe hap.py, sign off)

Split out of ticket 05. For each case: hand-work the expected counts, run hap.py, investigate any disagreement, get the human's sign-off, record the observed rule in ADR 0002 or 0003 where it affects results.

- Multi-allelic 1/2, phased `0|1`, missing GT `./.`, `0/0` query records, duplicate records.
- Spanning `*` alleles from overlapping deletions, complex records (REF and ALT both longer than 1).
- Multi-sample query VCF (hap.py probably uses the first sample, unverified).
- Truth records with FILTER `.` (the evaluation window includes them, ticket 02) and non-PASS truth records.
- Variants straddling a `-f` region edge: SNV at POS 250 (inside), 251 (outside), a truth deletion crossing 250. Spec rule 1 (truth_tp + truth_fn equals the region truth count) depends on this rule.

**Independent check:** hand-worked counts plus hap.py agreement (bio-tdd levels 1 and 4).

**Done when:** each case has a fixture, a signed-off expected result and, where it changes results, a decision record note.
- Breakend ALTs (`A[chr2:5[`) and `*` in the truth pass the ticket 05 symbolic check without widening the window; HG002 small-variant truth has none. Decide whether to reject breakends. Symbolic or breakend records in the query are not checked either.
- After sign-off, replace the rule 1 lower and upper bounds (`invariants.check_rule1`, bounds mode) with exact counts for straddling and non-simple records. Real data has 23 multi-allelic region records, so bounds mode is what ticket 07 would use today; also pin whether hap.py counts a hetalt 1/2 record once or once per allele, and how it types an un-preprocessed MNP or complex truth record (truth is not preprocessed).
- Rule 1 counts truth records with GT 0/0, `./.` or a half-call, which hap.py probably ignores (none in the slice): observe and, if confirmed, require a non-reference allele in `count_truth_records`.
- Risk, accepted by the human: rule 1 failures have no override. On a non-GIAB BED a record straddling a region edge makes the exact check fail; revisit after the straddle rule is pinned.
- `fp_gt`: hap.py's general definition (FP.gt versus FP.al; observed query_fp = fp_gt + FP.al on one case) is unverified.
- Decide whether an F1 of 0 with one undefined and one positive rate should be an error rather than a warning.
