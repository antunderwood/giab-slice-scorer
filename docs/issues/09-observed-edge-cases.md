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

## Proposal and sign-off status (2026-11-27)

- A sub-agent observed hap.py on 24 synthetic cases (25 runs, xcmp only): `docs/scoping/2026-11-27-ticket-09-proposal.md`, fixtures `tests/test-files/edge09/` (hand values in `expected_hand.tsv`, written before any hap.py run for the 19 round-1 cases; `expected_signed_overrides.tsv` for the observed values signed off for 1b and 2), generator `tests/make_edge09_files.py`, observation script `tests/edge09_observe.py` (not collected by pytest).
- Human decisions (2026-11-27): observed values signed off for the six disagreeing cases (1b, 2, 5b, 7a, 7b, 8); bounds mode replaced by the exact rule 1; truth `*` rejected; duplicates rejected for truth and query; truth half-calls rejected; a multi-sample query rejected; records without a called non-reference allele do not define the window; `fp_gt` wording fixed, no `fp_al` column; the vcfeval rerun is a task in ticket 07.

## Work notes (2026-11-27)

- Implemented: `region.iter_truth_records` yields `TruthRecord` (called alleles of the first sample) and rejects a truth without exactly one sample or without GT, symbolic and `*` alleles, half-calls (also `./0` and out-of-range allele indices), duplicates and unsorted input; `truth_windows` uses only records with a called non-reference allele; `invariants.count_truth_records` merges the region, uses the REF-span overlap rule, types each record once by its called alleles and counts skipped uncalled records (the `other` class and bounds mode are gone; `check_rule1` is exact; provenance `rule1` has `expected`, `definition` and `uncalled_in_region`); `vcfchecks.check_query_vcf` (one streaming pass: exactly one sample, sorted, no duplicates); `siteorder.SiteOrder` shared by the truth and query passes (constant memory).
- Tests: `tests/test_edge09.py` (independent rule 1 count equals the signed-off TRUTH.TOTAL for the 21 accepted cases; the 7 rejected cases raise before any Docker call and name the file; a Docker test per accepted case against the signed-off values), `tests/test_vcf_checks.py`, rewritten `tests/test_invariants.py`. Existing tests changed because of signed-off decisions: the bounds, `other` and star-is-other tests were removed or rewritten; the unsorted-truth test now expects a rejection (sorted input required); an out-of-order record list in an overlap test was sorted; message regexes follow the new wording.
- Round 3 (review follow-up, signed off): c12a to c12d (see `tests/test-files/edge09/README.md`).
- Human decisions: see the sign-off section above; also (review round) coordinate-sorted input required, a multi-sample truth rejected, the round 3 fixtures added before merging.
- Scope notes: a truth GT-less record, a sites-only query and unsorted input are errors by judgement of the implementer (reviewers agreed), listed in the spec. Breakends are deferred (not rejected; HG002 small-variant truth has none, checked on the chr20 slice). F1 of 0 with one undefined and one positive rate stays a warning. The rule 1 override risk is moot now that the straddle rule is pinned (overlap).
- Cases not observed: a multi-allelic record with only some ALTs called, haploid calls, `*` with other genotypes, a deletion spanning the gap between two BED intervals, vcfeval (ticket 07).
- Docker suite is 30 tests (about 5 minutes on arm64 emulation).
