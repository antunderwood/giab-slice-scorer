# 0002. Drive hap.py in Docker for small-variant comparison

- Status: accepted for xcmp (ratified by the human 2026-11-27 for the first real result; a vcfeval comparison remains a listed follow-up; see Amendment)
- Date: 2026-11-26
- Deciders: Anthony Underwood
- Kind: scientific

## Context

Compare an HG002 caller VCF to the GIAB v4.2.1 truth (GRCh38). hap.py is the GA4GH reference implementation for small variants (v0.3.15 latest seen; its RELEASES.md says rtg-tools 3.12.1 was bundled in some builds, but the BioContainers image does not ship `rtg`; release date unverified). rtg vcfeval is the alternative engine. Host is arm64, hap.py images are amd64 (emulated). Sources: github.com/Illumina/hap.py/releases, PMC6699627, visited 2026-11-26.

## Options considered

1. hap.py in Docker: standard metrics, slower under emulation
2. rtg vcfeval native: faster here, needs SDF, critiqued on dense clusters
3. Own comparer: rejected, normalisation and haplotype matching are hard to get right

## Decision

Wrap hap.py 0.3.15 from the BioContainers image `quay.io/biocontainers/hap.py@sha256:d63b963a6cb01b4830393b22369e7b91d298e4156dde353739e74e4cfa4f96d0` (linux/amd64), using hap.py's default `xcmp` matching engine with `--pass-only` and `-f <confident-region BED>`. The `vcfeval` engine does not run in this image (`rtg: command not found`, checked 2026-11-26), so vcfeval needs a different image or a bundled rtg-tools and is a separate decision. No custom matching logic.

## Consequences

Needs Docker at run time. Tool version, image digest, region and input checksums are written beside every result. Tests that need Docker are marked and skipped when it is absent.

## Amendment 2026-11-26 (ticket 01)

The pinned BioContainers image (`quay.io/biocontainers/hap.py@sha256:d63b963a...`) has no `rtg` on its PATH, so hap.py's `vcfeval` engine fails (`rtg: command not found`). Ticket 01 therefore passes `--engine xcmp` explicitly, with `--pass-only` and `-f <confident BED>`. GA4GH and the GIAB v4.2.1 benchmarking used the vcfeval engine, and xcmp is known to behave differently at complex and clustered loci. The ticket 01 fixtures (a simple homopolymer shift) cannot tell the two apart. Accepted for ticket 01 only; the human must ratify xcmp or move to an image or rtg-tools build with vcfeval before ticket 07 (real data). Per-variant output `happy.vcf.gz*` is deleted after parsing (restricted data policy).

## Observed hap.py behaviour (ticket 09, 2026-11-27; hap.py 0.3.15, xcmp only)

From 24 synthetic cases (proposal: docs/scoping/2026-11-27-ticket-09-proposal.md). vcfeval has not been run on them.

- The truth is not preprocessed; the query is. Mixed, MNP and complex hetalt query records are split into primitives, duplicate query records are merged, half-calls are promoted to het. SNP or INDEL query_tp therefore need not equal truth_tp for such records.
- A multi-allelic 1/2 truth record counts once. An MNP counts as one SNP; a complex or mixed record as one INDEL.
- `FP.gt` counts only false positives with the same alleles but another genotype (BK am). A query call matching one allele of a 1/2 truth record is a plain FP; `query_fp = fp_gt + FP.al` does not hold in general.
- Phase is ignored. The first sample column is used (by position, not name). A truth half-call (`./1`) never matches; a duplicate truth record adds an FN; a `*` truth record is dropped and the matching query call becomes an FP.
- `--pass-only` keeps FILTER `.` as well as PASS; non-PASS truth sites still produce query FPs.
- Decision (human, 2026-11-27): the tool rejects truth `*` and symbolic alleles, truth half-calls, duplicate truth and query records and a multi-sample query before hap.py runs. The xcmp observations should be rerun on vcfeval when the engine is decided (listed in ticket 07).

- Round 3 (ticket 09 review): a 1/2 hetalt record with two deletions, or a deletion and an insertion, counts once as INDEL on the truth side, while the query record is decomposed into two primitives (INDEL query_tp 2, truth_tp 1; signed off 2026-11-27). So every multi-allelic query record is decomposed, not only the mixed ones. An unphased 1/1 indel counts once on both sides.

- Records on a contig missing from the FASTA (ticket 10, 2026-11-27): hap.py exits 0 and silently drops them, without counting them as QUERY.UNK (hand prediction: non-zero exit or UNK; both wrong). The tool therefore rejects such records itself before hap.py runs.

## Ratification 2026-11-27

The human ratified hap.py's xcmp engine for the first real result (DeepVariant 1.0.0 HG002 against the chr20 slice, `docs/results/2026-11-27-hg002-chr20-deepvariant-1.0.0.md`). Results are xcmp-based. Moving to vcfeval, or comparing the two, needs an image or build with rtg-tools and a rerun of the ticket 09 fixtures and the real run; kept as a follow-up, not a blocker.
