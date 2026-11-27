# Real run: DeepVariant 1.0.0 HG002 against the GIAB v4.2.1 chr20 slice

Date 2026-11-27. Counts only; no variant records. Run by `truth-compare` at the commit that merged ticket 10 (clean working tree), engine hap.py 0.3.15 xcmp (ADR 0002, still to be ratified), image digest `sha256:d63b963a...`, linux/amd64 under emulation.

## Inputs (all outside the repo)

| Role | File | Source and checksum |
| --- | --- | --- |
| Truth | `dl/truth_chr20_slice.vcf` (HG002, 3,279 PASS records) | GIAB NISTv4.2.1 GRCh38 `HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` restricted to chr20:85259-1995502, verified identical (3,279 records; ticket 06); sha256 prefix `ddd4bf8f` |
| Confident region | `HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed` | confirmed by the human; sha256 prefix `fba9a57c` |
| Query | chr20 subset (tabix) of the DeepVariant 1.0.0 WGS case-study output, sample HG002 | `gs://deepvariant/case-study-outputs/1.0.0/WGS/output/HG002.output.vcf.gz` (136,167,438 bytes, GCS md5 verified, sha256 prefix `6fcc2246`, created 2023-04-18); subset sha256 prefix `aab74d86` |
| Reference | UCSC-style hg38 (25 contigs chr1 to chr22, X, Y, M, soft-masked) supplied by the human, sha256 prefix `8d5e868d`, 3,126,890,157 bytes | not the 195-contig no_alt analysis set; shared-contig lengths match both VCF headers |

A first candidate, the DeepVariant 1.6.0 case-study VCF, was **HG003**, not HG002, and was rejected (kept aside, not used). The 1.0.0 output is HG002 (header sample name verified).

## Result

Evaluation region: chr20, 296 intervals, 1,792,121 bases (truth window `[85258, 1995502)` intersected with the BED).

| Type | truth_tp | truth_fn | query_tp | query_fp | query_unk | fp_gt | recall | precision | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| SNP | 2,726 | 27 | 2,728 | 0 | 85,064 | 0 | 0.9902 | 1.0000 | 0.9951 |
| INDEL | 372 | 1 | 388 | 0 | 20,780 | 0 | 0.9973 | 1.0000 | 0.9987 |

- Checks: rule 1 passed exactly (independent count SNP 2,753 and INDEL 373 equals truth_tp + truth_fn, including the 23 multi-allelic region records); rule 2 passed; REF spot check 1,000 of 1,000 compared records match on chr20 for the truth and for the query; no query record on a contig missing from the FASTA; all 107,826 PASS query records on chr20.
- Plausibility bounds of the spec (SNP above 0.99, INDEL above 0.95 for recall and precision): met. For context only, the DeepVariant authors' own genome-wide numbers for this output (GIAB v4.2, vcfeval): SNP recall 0.9943, precision 0.9988; INDEL recall 0.9939, precision 0.9978. Differences of engine, truth version and region make an exact match meaningless.
- `query_unk` is large because the query covers all of chr20 and the evaluation region is 1.79 Mb of it.
- Zero false positives: if the truth slice were missing records inside its window, query calls there would have counted as false positives and lowered precision; none were seen, so the slice-completeness risk (ADR 0003) shows no sign of being real here (recall is unaffected by it). The slice was later verified identical to the full GIAB v4.2.1 region (ticket 06).

## Timings (arm64, amd64 emulation for hap.py)

- Whole run (`truth-compare`, chr20 query, 211,831 records): 2 min 55 s.
- Query pass (`check_query_vcf`) on the full whole-genome VCF (7.9M records, 4.85M PASS): 17 s. REF spot check up to chr20 in the same sorted file: 14 s.
- Subsetting the query to chr20 with tabix was done by hand because hap.py preprocesses every query record (not measured for the whole-genome VCF).

## Caveats

- xcmp is not yet ratified over vcfeval (ADR 0002); results are xcmp-based. DeepVariant 1.0.0 is not a current caller.
- Not tested: a whole-genome query passed straight to `compare()` (hap.py cost unknown).
