# Test files

All files are synthetic (kind: synthetic reference plus hand-designed variants; any data policy). Rebuild with `python3 tests/make_test_files.py` (stdlib only, fixed seed). The reference is a random 300 bp contig named chr20 and is NOT GRCh38. Sample names are `TRUTH` and `QUERY`.

| File | Purpose |
| --- | --- |
| ref.fa, ref.fa.fai | synthetic reference, chr20, 300 bp |
| confident.bed | confident region, chr20 0-250 (BED), i.e. positions 1-250 |
| truth.vcf, query.vcf | hand-designed variants below |
| expected_counts.tsv | expected counts per type, worked out by design (below), not from hap.py |

## Design (positions are 1-based VCF POS)

| ID | Pos | Truth | Query | Expected outcome |
| --- | --- | --- | --- | --- |
| T1 | 20 | SNV 0/1 | same | SNP TP |
| T2 | 40 | SNV 1/1 | same site, 0/1 | genotype mismatch: SNP truth FN and query FP |
| T3 | 60 | SNV 0/1 | absent | SNP FN |
| T4 | 80 | del CGT>C 0/1 | same | INDEL TP |
| T5 | 99 / 105 | ins C>CA at 99 (left-aligned, A-run 100-105) | A>AA at 105 (right-shifted) | INDEL TP (same haplotype) |
| T6 | 130 | ins C>CTT 0/1 | absent | INDEL FN |
| Q1 | 170 | absent | SNV 0/1 | SNP FP |
| Q2 | 200 | absent | del AC>A 0/1 | INDEL FP |
| Q3 | 220 | absent | SNV, FILTER=LowQual | excluded (PASS only) |
| Q4 | 240 | absent | SNV 0/1 | SNP FP |
| Q5 | 5 | absent | SNV 0/1 | excluded: inside the BED but before the truth window start (19), so unassessed; it would be an FP if the whole BED were used |
| T7 | 280 | SNV 0/1 | same | excluded (outside BED, both sides) |

## Expected counts (evaluation region = truth window [19, 280) intersected with confident.bed = chr20 [19, 250), PASS only, genotype-aware)

| Type | truth_tp | truth_fn | query_tp | query_fp | query_unk | fp_gt |
| --- | --- | --- | --- | --- | --- | --- |
| SNP | 1 (T1) | 2 (T2, T3) | 1 (T1) | 3 (T2, Q1, Q4) | 2 (Q5, T7: outside the evaluation region) | 1 (T2: genotype mismatch) |
| INDEL | 2 (T4, T5) | 1 (T6) | 2 (T4, T5) | 1 (Q2) | 0 | 0 |

SNP recall 1/3, precision 1/4, F1 2/7. INDEL recall 2/3, precision 2/3, F1 2/3. Precision differs from recall for SNP on purpose, so swapped fields fail.

Sign-off: design and expected counts signed off by the human on 2026-11-26, re-signed after Q4 was added the same day, and Q5 (counts unchanged) signed off with the ticket 02 region cases (bio-tdd level 1).

## Edge inputs (ticket 05; expected values hand-worked and signed off 2026-11-26)

| Files | Expected (evaluation region from the truth window and confident.bed) |
| --- | --- |
| empty_query.vcf (header only) with truth.vcf | SNP and INDEL: truth_tp 0, truth_fn 3, query_tp 0, query_fp 0; recall 0, precision NA, F1 0 |
| snv_truth.vcf (SNVs at 20, 60) with snv_query.vcf (SNVs at 20, 40) | SNP: 1, 1, 1, 1, recall = precision = F1 = 1/2. INDEL: all zero, rates NA |
| snv_truth.vcf with allfp_query.vcf (SNV at 40 only) | SNP: 0, 2, 0, 1; recall 0, precision 0, F1 0. INDEL: all zero, rates NA |
| snv_truth.vcf with indel_fp_query.vcf (deletion CG>C at 40) | INDEL: 0, 0, 0, 1; recall NA, precision 0, F1 0. SNP: 0, 2, 0, 0; recall 0, precision NA, F1 0 |
| truth.vcf and query.vcf bgzipped without an index (made in the test with pysam) | same as the main fixture |

NA rule (revised 2026-11-26 after review, human decision): recall is NA when truth has no variants of the type, precision is NA when the query has no assessed calls of the type. F1 is 0 when exactly one of them is NA (no true positive is possible) and NA only when both are NA. Hand values for the rows added after review (all-FP, indel FP, F1 = 0 for an empty query) signed off the same day.

## recorded/

`recorded/happy.summary.csv` is the real `happy.summary.csv` from running the pinned hap.py image (0.3.15, `--engine xcmp --pass-only -f confident.bed`) on these fixtures on 2026-11-26 (re-recorded after Q4 was added). `recorded/happy.runinfo.json` is its run record (arguments such as left-shift preprocessing, container uname). It lets parser tests run without Docker. It is a characterisation of the tool's output format only; correctness is judged against `expected_counts.tsv`. Re-record it if the pinned image changes.
