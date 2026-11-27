Part of: docs/spec.md
Blocked by: docs/issues/04-*.md, docs/issues/05-*.md, docs/issues/06-*.md, docs/issues/09-*.md
Labels: bio:ticket, bio:needs-human

# 07. Real run on the HG002 chr20 window

Human supplies the caller VCF (with caller, version and reference) and the GRCh38 no_alt FASTA with checksum. Run the CLI, measure time and memory against the spec targets (under 10 min, under 8 GB, unmeasured guesses), apply the plausibility bounds (SNV above 0.99, INDEL above 0.95) and record the result as counts only. No variant records in the repo or transcript.

**Independent check:** Plausibility bounds from the spec; not an exact match.

**Test that fails first:** Not code; a miss means investigate.

**Done when:** Result and measurements recorded in `docs/scoping/` or a log, counts only.

## Added from ticket 01 review

Metrics are xcmp-based (ADR 0002). Before this ticket the human must ratify xcmp or move to vcfeval; INDEL results at complex loci can differ between engines.
- Ticket 09 is done (rule 1 is exact, pinned on 28 synthetic cases including the two-indel hetalt class that makes up 21 of the 23 multi-allelic region records of the slice). The first real run is the first test of exact rule 1 on real data; a rule 1 error here means hap.py counted something the 24 observed patterns do not cover.
- Confirm that bgzip inputs work without an index on real chr20 (the ticket 05 evidence is the tiny fixtures only).
- Rerun the ticket 09 edge fixtures (`tests/test-files/edge09`, hap.py counts and rule 1) on vcfeval once xcmp versus vcfeval is decided (human decision 2026-11-27); the pinned rules were observed on xcmp only.
- Check that the real run passes rule 1 (exact since ticket 09); the independent count of the `dl/` slice (aggregates only) is SNP 2,753 and INDEL 373 (3,126 in total, 23 of them multi-allelic) in the region; two reviewers derived this independently of the package (aggregates only).
- Count the records of the full GIAB v4.2.1 truth in the chr20 region of `truth_chr20_slice.vcf` (tabix) and compare with 3,279: the slice origin is unknown (ADR 0003 open risk; human, 2026-11-27).
- Time the query pass (`check_query_vcf`, `ref_spot_check`) on the real caller VCF; the synthetic figure is 1.5 s per million records.

## Work notes (2026-11-27)

- Done with a public query: DeepVariant 1.0.0 HG002 WGS case-study output (the human had no call set; the 1.6.0 case-study VCF is HG003 and was rejected), the human's UCSC-style hg38 FASTA, the `dl/` truth slice and the confirmed BED. Result, provenance and timings: `docs/results/2026-11-27-hg002-chr20-deepvariant-1.0.0.md` (SNP recall 0.9902, precision 1.0000; INDEL recall 0.9973, precision 1.0000; plausibility bounds met; rule 1 exact on real data; REF check 1,000 of 1,000).
- Confirmed on real data: bgzip query without an index; the exact rule 1 including 23 multi-allelic region records; header-only extra contigs (170) only warn; query pass 17 s on 7.9M records.
- Observed: the query was subset to chr20 with tabix by hand (hap.py cost on a whole-genome query is unmeasured); htslib prints a harmless 'could not retrieve index file' for the unindexed subset.
- xcmp ratified by the human on 2026-11-27 (ADR 0002). Still open: the vcfeval rerun of the ticket 09 fixtures (follow-up); the full-VCF record count of the truth slice (origin unknown; zero false positives gives no sign of missing truth records); ticket 06 (GIAB source and release of `dl/`).
- Idea, not implemented: warn when the truth and query sample names are both present and differ in a way that suggests a different individual (a first candidate here was HG003); names legitimately differ often, so this needs a decision.
