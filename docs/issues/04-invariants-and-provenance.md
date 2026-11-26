Part of: docs/spec.md
Blocked by: docs/issues/01-*.md, docs/issues/02-*.md
Labels: bio:ticket

# 04. Rules that must always hold, plus provenance

Check truth_tp + truth_fn equals the truth records in the region per type; recompute recall and precision from counts to 1e-9; write `provenance.json` (hap.py version, image digest, command line, region interval and bases, sha256 of inputs); keep raw hap.py files. No per-variant records.

**Independent check:** Fixture counts and recomputation from them.

**Test that fails first:** Test that tampers with a count and expects the invariant check to fail.

**Done when:** All spec section 3 rules 1 and 2 are checks that pass on the fixture and fail on tampered input.

## Added from ticket 01 review

- Record the preprocessing settings from `happy.runinfo.json` (left-shift, decompose, window) and `--pass-only`, `--engine` in `provenance.json`.
- Per-variant `happy.vcf.gz*` is deleted after parsing (decided in ticket 01); keep it that way.
- Open question for the human: add `query_unk` and `fp_gt` columns to `summary.tsv`? A methods section should report query calls outside the region and genotype errors.
- Add a check that the pinned image digest matches the one the recorded fixture was made with.
- Put the evaluation region (interval count, bases, contigs, window per contig) into `provenance.json` and add it to the `summary.tsv` context; until then it is only in `region.bed` and the log (ticket 02).
- Apply rule 1 (truth_tp + truth_fn equals the region truth count) to zero-filled rows too, so a silently dropped type row cannot hide (ticket 05 review).
- summary.tsv differs from the raw happy.summary.csv for undefined rates (NA against hap.py's 0.0); say so in provenance or the README.
- Confirm in ticket 07 that bgzip inputs work without an index on real chr20; the evidence so far is the tiny fixtures only.
