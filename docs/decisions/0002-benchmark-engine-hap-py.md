# 0002. Drive hap.py in Docker for small-variant comparison

- Status: proposed (needs human ratification of the xcmp engine before ticket 07; see Amendment)
- Date: 2026-11-26
- Deciders: none (solo repo)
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
