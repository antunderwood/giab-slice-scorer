# 0002. Drive hap.py in Docker for small-variant comparison

- Status: proposed
- Date: 2026-11-26
- Deciders: none (solo repo)
- Kind: scientific

## Context

Compare an HG002 caller VCF to the GIAB v4.2.1 truth (GRCh38). hap.py is the GA4GH reference implementation for small variants (v0.3.15 latest seen, bundles rtg-tools 3.12.1; unverified release date). rtg vcfeval is the alternative engine. Host is arm64, hap.py images are amd64 (emulated). Sources: github.com/Illumina/hap.py/releases, PMC6699627, visited 2026-11-26.

## Options considered

1. hap.py in Docker: standard metrics, slower under emulation
2. rtg vcfeval native: faster here, needs SDF, critiqued on dense clusters
3. Own comparer: rejected, normalisation and haplotype matching are hard to get right

## Decision

Wrap hap.py (pinned image digest, to be recorded at build) with vcfeval as its internal matching engine setting recorded in the output. No custom matching logic.

## Consequences

Needs Docker at run time. Tool version, image digest, region and input checksums are written beside every result. Tests that need Docker are marked and skipped when it is absent.
