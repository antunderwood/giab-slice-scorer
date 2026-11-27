Part of: docs/spec.md
Blocked by: none
Labels: bio:ticket, bio:needs-human, bio:ready-for-agent

# 06. Decide the confident-region BED and dl/ provenance

Human confirms the `noinconsistent` BED is the intended confident region and records the GIAB source and release of the `dl/` files. Update `reference.source` and `reference.release` in `.bio-skills.yaml`, and add a decision record if the BED choice changes any result.

**Independent check:** Human confirms against the GIAB README for v4.2.1.

**Test that fails first:** Not code: `.bio-skills.yaml` still says `source: other`, `release: unknown`.

**Done when:** Config and decision record updated.

## Added from ticket 02 review

- Record how `dl/truth_chr20_slice.vcf` was made (command and source). If possible, count records in the same region of the full GIAB v4.2.1 VCF with tabix and compare with 3,279; a mismatch means the evaluation window is not complete (ADR 0003 open risk).

## Decisions so far (2026-11-27)

- Confident region: the human confirmed `HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed` as the intended file.
- Slice origin: unknown (human, 2026-11-27). The ADR 0003 completeness risk stays open; ticket 07 gets the full-VCF record-count check.
- Still open: the GIAB source and release for `reference.source` and `reference.release` in `.bio-skills.yaml` (left as `other` and `unknown` with a TODO).

## Closed 2026-11-27

- Source given by the human: `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38` (GIAB, HG002 NA24385, NISTv4.2.1, GRCh38). Verified: the files exist (VCF 156,252,944 bytes, index 1,657,747 bytes, BED 11,494,021 bytes); the local BED has the same sha256 as the remote one; the local `.tbi` size matches; the full VCF region `chr20:85259-1995502`, streamed with tabix, has 3,279 records with the same hash as `truth_chr20_slice.vcf` over CHROM, POS, REF, ALT, FILTER and the sample column.
- Config: `.bio-skills.yaml` records the truth source under `truth:` (the `reference:` entry is the genome: the user's UCSC-style hg38 used for the real run). The ADR 0003 completeness risk is resolved.
- Done when: config and decision record updated. Met.
