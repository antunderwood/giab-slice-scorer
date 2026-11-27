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

## Work notes (2026-11-26, updated 2026-11-27)

- Done: `summary.py` (Row, rates, summary.tsv format with `query_unk` and `fp_gt`, as the human decided), `invariants.py` (rule 1 exact-or-bounded as decided, returning the mode and counts for provenance; rule 2 re-reads summary.tsv and checks rates within 1e-9 with NA exactly where a denominator is zero), `provenance.py` (`provenance.json`), `compare()` rewired.
- Fail-closed (review blockers fixed): `summary.tsv` is written to a temp file, checked and only then moved into place; outputs of an earlier run in `out_dir` are removed first; a hap.py failure also writes a `failed` provenance and per-variant output is deleted in a `finally`; provenance errors cannot mask the real error; absolute paths are scrubbed from `checks`.
- Rule 1 independent count: pysam over PASS or unfiltered truth records, 0-based start inside the region (spans sorted inside the function); hand-worked unit cases including interval boundaries. `*` ALT counts as other. On the main fixture hap.py agrees (SNP 3, INDEL 3).
- Rule 2 is a self-consistency check of the writer (it uses the same `rates()`); the independent evidence is the 1e-6 hap.py cross-check, now recorded as `rates_vs_happy`, plus `TRUTH.TOTAL == TP + FN` checked at parse time. A warning is logged when F1 is 0 only because one rate is undefined while the other is positive.
- Expected `query_unk` (SNP 2: Q5 and T7 outside the region) and `fp_gt` (SNP 1: T2) derived from the signed-off design table and confirmed by hap.py; in `expected_counts.tsv`.
- Pinned image check: `tests/test-files/recorded/image.txt` plus a fast test. Recorded summary and run record re-recorded (now with `--no-fixchr`).
- Provenance: inputs by basename and sha256 (never absolute paths), first sample names, preprocessing settings (decompose, norm, preprocess window, gender added), evaluated contigs, docker platform and image id, pysam and htslib versions, git dirty flag on tracked files only.
- Human decisions this ticket: rule 1 exact when all region records are simple, bounds otherwise; `query_unk` and `fp_gt` added; bounds-mode validation and tightening stay in ticket 09 with ticket 07 blocked by 09; no rule 1 override for now; `summary.tsv` keeps the spec columns (region context in `provenance.json`).
- Not done here: validating bounds mode against hap.py (ticket 09), bgzip-without-index confirmation on real chr20 (ticket 07), two passes over the truth VCF (cost on a genome-wide truth unmeasured), `derive_region(truth, bed, windows=None)` keeps its optional parameter.
