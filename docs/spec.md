# Spec: compare a caller VCF to the HG002 truth

Labels: bio:spec. Scoping: docs/scoping/2026-11-26-hg002-truth-comparison.md. Decisions: 0002, 0003.

## 1. Problem

We need to know how well a query call set reproduces the HG002 GRCh38 v4.2.1 truth set. The only truth file in the repo is a chr20 slice (3,279 records, `chr20:85,259-1,995,502`), so metrics are only valid in the evaluation region (truth window intersected with the confident region, see GLOSSARY.md). The comparison itself is hard to get right, so we wrap hap.py rather than reimplement it (ADR 0002).

## 2. Outcome

A Python CLI and small library. Given truth VCF, query VCF, benchmark BED and reference FASTA, it writes a TSV of SNV and INDEL counts and rates for the evaluation region, plus the raw hap.py output and a provenance file. One user: the bioinformatician running benchmarks locally.

## 3. Scientific requirements

- **Inputs:**
  - Truth VCF (uncompressed or bgzip), query VCF, BED, reference FASTA with `.fai`.
  - Reference is GRCh38 no_alt analysis set, `chr` contig names. Annotation not applicable.
  - VCF POS is 1-based. BED is 0-based half-open. Internal intervals are 0-based half-open.
- **Evaluation region (ADR 0003):** per truth contig, over PASS (or unfiltered) truth records, window = [min POS - 1, max(POS + len(REF) - 1)) as 0-based half-open, intersected with the BED, written to `region.bed` and reported in the log and in `provenance.json` (`region`) with interval count and total bases.
- **Outputs:** `summary.tsv` with one row per type (SNP, INDEL) and columns truth_tp, truth_fn, query_tp, query_fp, query_unk, fp_gt, recall, precision, f1. `query_unk` counts query calls hap.py did not assess (chiefly outside the evaluation region). `fp_gt` counts false positives from a genotype mismatch at a site that matches on alleles; it is a subset of `query_fp`, not additional (and such a record is also a truth FN). `region.bed` (the evaluation region) is written beside it. The region context (interval count, bases, contigs, per-contig window) lives in `provenance.json`, not in `summary.tsv` (decision 2026-11-27). `provenance.json` holds: the status and the result of each check (rule 1 with mode exact or bounds and the counts, rule 2, the hap.py cross-check); the hap.py version, image reference and `RepoDigests`, the image id and the docker platform flag (emulated amd64 on arm64); the hap.py arguments (container paths) and the settings from its run record (the `final_args` keys listed in `provenance.SETTINGS`: engine, pass-only, fixchr, left-shift, decompose, norm, truth preprocessing, the preprocessing window (`preprocess_window`, 10000) and the superlocus `window` (50), gender and others); the evaluation region (0-based half-open: interval count, bases, evaluated contigs, per-contig truth window); sha256 and size of every input by basename (never personal paths) plus the first sample name of the truth and query VCFs (hap.py uses the first sample); the git commit and dirty flag (tracked files) and sha256 of `uv.lock` when run from a checkout; the Python, pysam and bundled htslib versions, the platform, the tool version and the date; and a note that `summary.tsv` reports undefined rates as NA where `happy.summary.csv` keeps hap.py's raw values. Raw hap.py aggregate files are kept; per-variant output is always deleted. Outputs of an earlier run in the same output directory are removed first. After hap.py starts, `provenance.json` is written on success and on failure (status `failed`, the failing step in `checks`); `summary.tsv` is written only when parsing and rules 1 and 2 pass. Failures before hap.py starts (inputs, contig checks, region, Docker) write nothing.
- **Rules that must always hold, each a pass/fail check:**
  1. truth_tp + truth_fn equals the truth records in the evaluation region, per type. Counted independently with pysam (PASS or unfiltered truth records whose 0-based start lies in the region; SNV = single-base REF and one single-base ALT, indel = one ALT with a 1-base REF or ALT and a shared anchor). Exact when every region record is simple; otherwise the simple count is a lower bound (error, which catches dropped or zero-filled rows) and simple + other (multi-allelic, MNP, complex) an upper bound (warning only). hap.py's rule for records straddling a region edge and its counting of non-simple records are unverified (ticket 09), which is why the bounds exist.
  2. recall = truth_tp / (truth_tp + truth_fn) and precision = query_tp / (query_tp + query_fp), recomputed from the counts and equal to the reported values to 1e-9. A rate whose denominator is zero is undefined and reported as `NA`: recall when truth has no variants of the type, precision when the query has no assessed calls of the type; no error. F1 is 0 when exactly one of them is `NA` (no true positive is possible) and `NA` only when both are. For these cases hap.py reports 0.0 or an empty value, which is accepted but never used; summary.tsv therefore differs from the raw `happy.summary.csv` (for example precision `NA` against hap.py's 0.0). Records outside the region or unknown to hap.py are excluded from the denominators.
  3. The tool fails with a clear error, before running hap.py and before any container starts, if: a truth or query VCF header names a contig missing from the FASTA, or gives a length that differs from the FASTA `.fai`; truth and query headers share no contig; the BED and the truth records share no contig name; or a BED interval ends beyond the FASTA contig length. A VCF header with no `##contig` lines is an error (add them with `bcftools reheader --fai`). A BED contig missing from the FASTA is an error. A truth contig with no BED interval, and BED contigs with no truth records, are one bounded warning each. A header contig without a length skips the length check with a warning (the build is then not verified for it). A chr-prefix mismatch is rejected even though hap.py 0.3.15 `--fixchr` (default auto) would silently rename it, and `--no-fixchr` is passed so no renaming happens behind our back; revisit if users ask. Known limitation (ticket 10): the checks read headers only, so records that use a contig missing from their own header, query records on contigs outside the evaluation region (they become UNK silently), and the sequence-level build (REF alleles) are not verified.
  4. The region is never typed in or defaulted to the whole BED.
- **Independent check:** a hand-built tiny truth, query and synthetic FASTA (about 10 variants: SNV, indel, an unnormalised indel, a genotype mismatch, a query-only FP, a truth-only FN, a variant outside the BED). Expected TP, FP and FN counts are worked out by hand and stored as an expected fixture before the code is written. The synthetic FASTA is not GRCh38 and is labelled as such.
- **Plausibility check (not an exact match):** on the real run, SNV recall and precision above 0.99 and INDEL above 0.95 for a modern caller. These bounds are an unverified expectation. A miss means investigate, not auto-fail.
- **hap.py summary** (verified on the pinned image, ticket 01): rows `Type` in {SNP, INDEL} with `Filter == PASS`; counts `TRUTH.TOTAL` (must equal TP + FN), `TRUTH.TP`, `TRUTH.FN`, `QUERY.TOTAL`, `QUERY.FP`, `QUERY.UNK`, `FP.gt`. There is no `QUERY.TP` column: query_tp = QUERY.TOTAL - QUERY.FP - QUERY.UNK (checked against `happy.extended.csv`). Recall, precision and F1 are recomputed from the integer counts (F1 = harmonic mean of precision and recall) and cross-checked against hap.py's 6-decimal METRIC.* values within 1e-6 (for undefined rates hap.py must report NaN or 0.0; an empty value is also accepted where ours is exactly 0.0). Rule 2's 1e-9 check re-reads `summary.tsv` and recomputes with the same definitions: it guards the writer and the serialisation (a self-consistency check, not an independent one). The independent evidence for the rates is the 1e-6 cross-check against hap.py's METRIC.* values at parse time (recorded in provenance as `rates_vs_happy`) and the hand-worked expected values in the tests.
- **Assumptions:** ADR 0002 (hap.py in Docker, matching engine xcmp, pending human ratification), ADR 0003 (evaluation region). Metrics are xcmp-based.

## 4. Engineering requirements

- Library: `compare(truth, query, bed, reference, out_dir) -> Summary` (typed). The CLI is a thin wrapper, name to be agreed in tickets.
- Python >= 3.12 (as in `pyproject.toml`), uv, pytest, ruff, pyright. Dependency: pysam for reading truth records (window) and, in ticket 03, headers and contig checks.
- Platforms: macOS arm64 (amd64 image under emulation) and linux x86_64. Docker required at run time.
- Target for the real run on the 1.9 Mb window: under 10 min and under 8 GB RAM on this laptop. These are guesses to be measured.

## 5. Feedback loop

`uv run pytest -m "not docker"` covers region derivation, contig checks and summary parsing on the tiny fixtures, within `feedback_loop.max_seconds` (60 s). `uv run pytest -m docker` runs the tiny end-to-end through hap.py. Measured in ticket 01: the two docker tests take about 17 s on arm64 emulation with the image cached, so they fit the 60 s limit.

## 6. Out of scope

Structural variants and Truvari, rtg vcfeval as a second engine, downloading references or call sets, per-variant output, stratified metrics, other samples, plots.

## 7. Open questions

| Question | Owner | Blocking |
| --- | --- | --- |
| Path and provenance of the caller VCF | user | needs-human, real run only |
| Reference FASTA path and checksum | user | needs-human, any hap.py run |
| GIAB source and release of `dl/` files | user | no |
| Is the `noinconsistent` BED the intended confident region | user | no, check before reporting |
| ~~Pinned hap.py image and digest~~ | agent | resolved in ticket 01 (ADR 0002) |
| Ratify xcmp or move to vcfeval | user | needs-human, before ticket 07 |

## 8. Data policy note

`restricted`. Fixtures are hand-written or synthetic. `dl/` records are never printed or committed, and outputs hold counts only.

## Tickets

- [x] 01 first-version-end-to-end (pending merge)
- [x] 02 evaluation-region (pending merge)
- [x] 03 contig-checks (pending merge)
- [x] 04 invariants-and-provenance (pending merge)
- [x] 05 edge-inputs (core, pending merge)
- [ ] 06 confident-region-and-provenance (needs-human)
- [ ] 07 real-run-hg002-chr20 (needs-human)
- [x] 08 packaging-and-checks (pending merge)
- [ ] 10 record-level-checks
- [ ] 09 observed-edge-cases (needs-human)

Details in `docs/issues/`.
