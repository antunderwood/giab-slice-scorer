# 0003. Evaluate in truth window intersected with benchmark BED

- Status: accepted (implemented in ticket 02; window convention clarified there)
- Date: 2026-11-26
- Deciders: Anthony Underwood
- Kind: scientific

## Context

dl/truth_chr20_slice.vcf holds 3,279 PASS records spanning chr20:85,259-1,995,502 (from the file). The benchmark BED has 10,192 chr20 intervals (56.9 Mb). Using the whole chr20 BED would count truth variants absent from the slice as false negatives and deflate recall.

## Options considered

1. Truth window intersected with BED: valid recall, window derived from the truth file
2. Whole chr20 BED: misleading recall with this slice
3. Fetch the full GIAB v4.2.1 chr20 truth: valid but needs a download and verified checksum

## Decision

Window per truth contig = [min start, max stop) in 0-based half-open coordinates over truth records that are PASS or have no filter set (FILTER '.'); in VCF terms [min POS - 1, max(POS + len(REF) - 1)), so a deletion at the end is covered. The evaluation region is the window intersected with the benchmark BED (overlapping and adjacent BED intervals merged), written to `region.bed` and logged with interval count and total bases. It is passed to hap.py as the confident region (`-f`). It is an error if nothing remains. A full truth VCF can replace the slice later with no code change.

## Consequences

Precision is also evaluated only inside this window, so query calls outside it are ignored. Reported metrics are for the window, not chr20 or the genome, and must say so.

## Caveats and open risks (ticket 02 review, 2026-11-26)

- **Slice completeness (resolved 2026-11-27).** The window assumes the truth slice has no missing records between its first and last record. Checked against the source: `dl/truth_chr20_slice.vcf` is exactly the GIAB v4.2.1 HG002 GRCh38 benchmark VCF (`https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`) restricted to `chr20:85259-1995502`: 3,279 records in both, identical hash over CHROM, POS, REF, ALT, FILTER and sample columns, and no record starting before the window overlaps it. The local BED is byte-identical to the GIAB `noinconsistent` BED (sha256 `fba9a57c...`), and the local index size matches the GIAB index.
- **Edge effects.** A query indel whose representation falls before the first truth record is unassessed while its truth record can count as FN; hap.py's haplotype blocks can include records outside `-f`. At most a few variants per region edge. hap.py's rule for a variant straddling a region boundary is REF-span overlap (observed in ticket 09, including a deletion with only its anchor base inside the region end).
- **FILTER '.'.** Truth records with FILTER '.' are counted like PASS (hap.py `--pass-only` keeps both; observed in ticket 09). All 3,279 slice records are PASS.
- **Window records (ticket 09, human decision 2026-11-27).** Only truth records with a called non-reference allele in the first sample define the window; a trailing `0/0` or `./.` record cannot widen it.
- **Region-edge rule (observed in ticket 09).** hap.py assesses a record when its REF span overlaps the evaluation region, not only when its start is inside; rule 1 uses the same overlap rule. Non-PASS truth sites still produce query false positives.
- **Symbolic ALT or INFO/END** records in a truth would widen the window (pysam stop uses END); they are rejected with `HappyError` (ticket 05): any counted truth record whose stop differs from POS + len(REF).
- **Full-genome truth later.** The window then becomes effectively the whole BED, so a query that covers only part of the genome would deflate recall.
- **Scope of results.** Metrics are recall and precision within the evaluation region (window intersected with BED), not chr20-wide or genome-wide. `summary.tsv` does not carry the region; it is in `region.bed`, the INFO log line and `provenance.json` (`region`, ticket 04).

- The rejections of `*`, half-calls and duplicates were checked against the chr20 slice only (it has none); genome-wide GIAB releases are unverified.
