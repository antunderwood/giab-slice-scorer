# 0003. Evaluate in truth window intersected with benchmark BED

- Status: proposed
- Date: 2026-11-26
- Deciders: none (solo repo)
- Kind: scientific

## Context

dl/truth_chr20_slice.vcf holds 3,279 PASS records spanning chr20:85,259-1,995,502 (from the file). The benchmark BED has 10,192 chr20 intervals (56.9 Mb). Using the whole chr20 BED would count truth variants absent from the slice as false negatives and deflate recall.

## Options considered

1. Truth window intersected with BED: valid recall, window derived from the truth file
2. Whole chr20 BED: misleading recall with this slice
3. Fetch the full GIAB v4.2.1 chr20 truth: valid but needs a download and verified checksum

## Decision

Regions = [min POS, max POS] of the truth records on each contig, intersected with the benchmark BED; reported with the interval and total bases. A full truth VCF can replace the slice later with no code change.

## Consequences

Precision is also evaluated only inside this window, so query calls outside it are ignored. Reported metrics are for the window, not chr20 or the genome, and must say so.
