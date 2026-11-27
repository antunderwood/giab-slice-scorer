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
