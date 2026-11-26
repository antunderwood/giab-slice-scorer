Part of: docs/spec.md
Blocked by: none
Labels: bio:ticket, bio:ready-for-agent

# 01. First version end to end on tiny fixtures

Hand-built truth VCF, query VCF, synthetic FASTA (not GRCh38, labelled) and BED under `tests/test-files/`. Work out expected TP/FP/FN counts by hand and commit them as an expected fixture first. Then `compare()` and a thin CLI run hap.py in Docker (pinned image digest) and write `summary.tsv`. Replace the from-memory hap.py column names with the real ones. Store the raw hap.py output of the synthetic fixture as a recorded fixture so parser tests run without Docker. Mark Docker tests `docker`.

**Independent check:** Hand-computed counts for about 10 variants (SNV, indel, unnormalised indel, genotype mismatch, query-only FP, truth-only FN, variant outside the BED).

**Test that fails first:** Parser test against the expected counts fails (no code yet).

**Done when:** `uv run pytest -m "not docker"` passes and is the fast check; `-m docker` passes with the image cached; summary.tsv matches the expected counts.

## Work notes (2026-11-26)

- Image pinned: quay.io/biocontainers/hap.py@sha256:d63b963a... (0.3.15). `vcfeval` fails in it (no `rtg`), so `--engine xcmp` is passed explicitly (ADR 0002 amended; needs human ratification before ticket 07).
- Real hap.py summary columns: `Type, Filter, TRUTH.TOTAL, TRUTH.TP, TRUTH.FN, QUERY.TOTAL, QUERY.FP, QUERY.UNK, FP.gt, FP.al, METRIC.Recall, METRIC.Precision, METRIC.Frac_NA, METRIC.F1_Score, ...`. No `QUERY.TP`; derived as `QUERY.TOTAL - QUERY.FP - QUERY.UNK`. Rates are recomputed from counts and cross-checked against hap.py.
- hap.py agrees with the signed-off hand counts. The `Filter == PASS` rows are used.
- Timing: fast check 0.02 s; docker tests (2) about 17 s on arm64 emulation with the image cached.
- Review (three axes) led to: rates from counts, summary.tsv content tests, docker/fai/input errors as HappyError, exit code 1 for runtime errors, SNP then INDEL order, per-variant `happy.vcf.gz*` deleted, `region.bed` renamed `confident.bed`, fixture Q4 (240) added so precision differs from recall (re-signed by the human), stderr warning that the whole BED is the evaluation region, recorded runinfo stored.
- Beyond the ticket text: input existence check, printing summary to stdout, the warning.
- Transitional: `-f confident.bed` is the evaluation region; the truth window is ticket 02. Contig checks are ticket 03.
- Package renamed from `package` to `truth-compare` (module `truth_compare`, CLI `truth-compare`); name confirmed by the human.
- Mechanism that matched the unnormalised insertion (T5) is unverified: it may be xcmp haplotype comparison or hap.py's default preprocessing (`preprocessing_leftshift: true`, see recorded runinfo). `FP.al` values are unexplained and not used.
