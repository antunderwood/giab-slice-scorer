# Ticket 09 proposal: observed edge cases (for human sign-off)

- Date: 2026-11-27
- Ticket: docs/issues/09-observed-edge-cases.md
- Status: superseded. This was the candidate proposal; the human signed off the decisions on 2026-11-27 and ticket 09 implemented them (see `docs/issues/09-observed-edge-cases.md`). The per-case observations remain the evidence. Original status: CANDIDATE, nothing signed off, no file under `src/` changed.
- Base: `main` after the ticket 04 merge

## What was done

1. Built 24 tiny truth/query pairs on the synthetic 300 bp chr20 reference (`tests/test-files/ref.fa`, NOT GRCh38) with `tests/make_edge09_files.py` (stdlib only). Output: `tests/test-files/edge09/<case>/{truth.vcf,query.vcf,confident.bed}`. Every indel is asserted to be neither left- nor right-shiftable.
2. Wrote the hand-worked hap.py counts and the hand-worked rule 1 outcome for each case into `tests/test-files/edge09/expected_hand.tsv` (generated from the `HAND` table in the script) BEFORE running hap.py. Round 1 (19 cases): sha256 `55bdc08d...` at 11:00:09 GMT, first hap.py run about 11:00:30. Round 2 (5 follow-up cases) was appended later (sha256 `5ff4ee91...`); the round 1 rows were not edited after the observation. Three round 2 cases (8b, 8c, 9b) use what round 1 showed, so they are weaker as an independent check (said in each table).
3. Ran hap.py with `tests/edge09_observe.py` (not collected by pytest): same image digest, platform, mounts and arguments as `compare()` (`--pass-only --no-fixchr --engine xcmp -f region.bed`), with the region derived exactly as `compare()` does (truth window intersected with the BED). Then `parse_summary()`, `count_truth_records()` and `check_rule1()` from `src/` were applied unchanged. Per-record hap.py annotations (`BD`, `BK`, `BVT`, `BLT`) were kept for diagnosis because the data are synthetic.

hap.py runs: 25 (1 smoke run of case 1a, 19 in round 1, 5 in round 2), all exit 0. Raw outputs are in the session scratchpad only (`edge09/` and `edge09b/`, `observed.tsv` and `<case>/records.tsv`); rerun `uv run python tests/edge09_observe.py OUT_DIR [CASE ...]` to reproduce (about 15 s per case on arm64 with amd64 emulation).

## Notation

Counts are written `TRUTH.TOTAL/TP/FN ; QUERY.TOTAL/FP/UNK ; FP.gt`, per type. "absent" means hap.py wrote no row for that type (`parse_summary` turns it into zeros). Rule 1 counts are `(snp, indel, other)` from `count_truth_records`. Flanks F are simple 0/1 SNVs at POS 20 and 200 present in both files (TP in every case that uses them). Unless stated, `confident.bed` is `chr20 0 250` and the evaluation region is `[19, 200)` (0-based half-open). Case 11 uses `chr20 30 250` (positions 31 to 250).

## Results per case

### Case 1a: multi-allelic 1/2 with two SNV alts (truth and query identical)

| Field | Value |
| --- | --- |
| Fixture | `c01a_hetalt_snv`: F plus `50 A C,G 1/2` in both files |
| Hand-worked | SNP 3/3/0 ; 3/0/0 ; 0. INDEL 0 |
| Reasoning | Truth is not preprocessed (`preprocessing_truth: false` in the run record), so the 1/2 record stays one record; hap.py counts output records, so it is counted once, typed SNP because both alleles are SNVs. |
| Observed | SNP 3/3/0 ; 3/0/0 ; 0. INDEL absent. Truth record: BD TP, BLT hetalt, BVT SNP; query kept as one record (GT 2/1). |
| Agreement | yes. A hetalt record is counted ONCE, not once per allele. |
| Rule 1 | counts (2,0,1), bounds mode: SNP 3 within [2, 3], pass. |
| Proposed rule | Count a multi-allelic record once; SNP when every called allele has the length of REF. |

### Case 1b: truth 1/2, query calls only one of the two alleles (0/1)

| Field | Value |
| --- | --- |
| Fixture | `c01b_hetalt_snv_query_het`: truth `50 A C,G 1/2`; query `50 A C 0/1` |
| Hand-worked | SNP 3/2/1 ; 3/1/0 ; 1 |
| Reasoning | The query allele C is one of the truth alleles, genotype differs, so I expected an allele match (BK am) and FP.gt 1. |
| Observed | SNP 3/2/1 ; 3/1/0 ; 0 (FP.al 0). Truth BD FN with BK `.`; query BD FP with BK `.`. |
| Agreement | NO (FP.gt 0, not 1). A partial hetalt match is not an allele match for hap.py; this FP is in neither FP.gt nor FP.al. |
| Rule 1 | (2,0,1), bounds: SNP 3 within [2, 3], pass. |
| Proposed rule | Document `fp_gt` as "FP whose query alleles equal the truth alleles at the site but with another zygosity (BK am)". `query_fp = fp_gt + FP.al` is false in general (also false in cases 5a, 5b, 6, 10a). |

### Case 2: mixed SNV plus deletion multi-allelic record

| Field | Value |
| --- | --- |
| Fixture | `c02_hetalt_mixed`: F plus `50 AT A,CT 1/2` in both files (A>C at 50, and deletion of T) |
| Hand-worked | SNP 2/2/0 ; 2/0/0 ; 0. INDEL 1/1/0 ; 1/0/0 ; 0 |
| Reasoning | Truth: one record, typed INDEL because one allele changes length. Query: like 1a, I expected the record to stay whole. |
| Observed | SNP 2/2/0 ; 3/0/0 ; 0. INDEL 1/1/0 ; 1/0/0 ; 0. Truth one record (INDEL, hetalt, subtypes d1_5 and tv). Query split by preprocessing into `50 A C 0/1` (SNP TP) and `50 AT A 0/1` (INDEL TP). |
| Agreement | Truth: yes. Query: NO (SNP QUERY.TOTAL 3, not 2). The query is decomposed, the truth is not, so SNP query_tp (3) exceeds SNP truth_tp (2). |
| Rule 1 | (2,0,1), bounds: SNP 2 within [2, 3], INDEL 1 within [0, 1], pass. |
| Proposed rule | Truth record with any called allele whose length differs from REF counts once as INDEL. Note in ADR 0002 that recall and precision count different units for mixed, MNP and complex truth records. |

### Case 3a: MNP truth record

| Field | Value |
| --- | --- |
| Fixture | `c03a_mnp`: F plus `60 AC CA 0/1` in both files |
| Hand-worked | SNP 3/3/0 ; 4/0/0 ; 0 |
| Reasoning | Truth MNP stays one record (no truth preprocessing), typed SNP (equal lengths). Query is decomposed into primitives (`preprocessing_decompose: true`): two SNVs. |
| Observed | SNP 3/3/0 ; 4/0/0 ; 0. Truth MNP: BD TP, BVT SNP. Query: `60 A C` and `61 C A`, both TP. |
| Agreement | yes |
| Rule 1 | (2,0,1), bounds: SNP 3 within [2, 3], pass. |
| Proposed rule | MNP (REF and ALT of equal length above 1) counts once as SNP. |

### Case 3b: complex truth record (REF and ALT both longer than 1, different lengths)

| Field | Value |
| --- | --- |
| Fixture | `c03b_complex`: F plus `60 ACT GT 0/1` in both files |
| Hand-worked | SNP 2/2/0 ; 3/0/0 ; 0. INDEL 1/1/0 ; 1/0/0 ; 0 |
| Reasoning | Truth complex record once, as INDEL (lengths differ). Query decomposed into one SNV and one deletion. |
| Observed | Same. Truth: INDEL, subtype c1_5 plus ti. Query: `60 A G` (SNP TP) and `60 AC A` (INDEL TP). |
| Agreement | yes |
| Rule 1 | (2,0,1), bounds: SNP 2 within [2, 3], INDEL 1 within [0, 1], pass. |
| Proposed rule | Complex record counts once as INDEL. |

### Case 4: phased genotypes

| Field | Value |
| --- | --- |
| Fixture | `c04_phased`: truth 30 `0\|1`, 60 `0\|1`, 90 `1\|1`, 120 `0\|1`, 125 `1\|0`; query 30 `1\|0`, 60 `0/1`, 90 `1/1`, 120 `0\|1`, 125 `0\|1` (trans in truth, cis in query at 120/125) |
| Hand-worked | SNP 5/5/0 ; 5/0/0 ; 0 |
| Reasoning | hap.py compares genotypes, not phase. |
| Observed | SNP 5/5/0 ; 5/0/0 ; 0 |
| Agreement | yes. Phase is ignored, even for a cis/trans conflict 5 bp apart. |
| Rule 1 | (5,0,0), exact, pass. |
| Proposed rule | None in code. Note in ADR 0002 that phasing is not evaluated. |

### Case 5a: missing genotype `./.`

| Field | Value |
| --- | --- |
| Fixture | `c05a_missing_gt`: truth F plus `50 ./.`; query F plus `50 0/1` and `150 ./.` |
| Hand-worked | SNP 2/2/0 ; 3/1/0 ; 0 |
| Reasoning | A `./.` record carries no alternate allele, so it is not a truth variant; the query call at 50 is then an FP with no allele match; the query `./.` is not a call. |
| Observed | SNP 2/2/0 ; 3/1/0 ; 0. Truth 50: NOCALL. Query 150 is absent from the output. |
| Agreement | yes |
| Rule 1 | (3,0,0), exact: ERROR "SNP truth_tp + truth_fn = 2 but the evaluation region holds 3". Spurious: our count includes the `./.` record. |
| Proposed rule | `count_truth_records` counts only records whose genotype has at least one called non-reference allele. |

### Case 5b: half-calls `./1`

| Field | Value |
| --- | --- |
| Fixture | `c05b_half_call`: truth F plus `50 ./1`; query F plus `50 0/1` and `150 ./1` |
| Hand-worked | SNP 3/3/0 ; 4/1/0 ; 0 |
| Reasoning | Treat the missing allele as reference: truth `./1` behaves like 0/1 and matches the query 0/1 (TP); query `./1` at 150 behaves like 0/1 and is an FP. |
| Observed | SNP 3/2/1 ; 4/2/0 ; 0. Truth 50: BD FN, BLT halfcall (counted, never matched). Query 50: FP. Query 150 appears in the output as 0/1, FP. |
| Agreement | NO. The truth half-call is counted but stays FN against a matching het call (and the query call there is FP); the query half-call is promoted to 0/1. |
| Rule 1 | (3,0,0), exact, pass (we count the half-call, as hap.py does). |
| Proposed rule | Keep counting truth half-calls in rule 1, but warn or fail on them, since each one cost a TP and added an FP here. Only a query 0/1 was tested. |

### Case 6: `0/0` records

| Field | Value |
| --- | --- |
| Fixture | `c06_homref`: truth F plus `50 A C 0/0`; query F plus `50 0/1` and `150 0/0` |
| Hand-worked | SNP 2/2/0 ; 3/1/0 ; 0 |
| Reasoning | 0/0 is not a variant on either side. |
| Observed | SNP 2/2/0 ; 3/1/0 ; 0. Truth 50 shows BD FN with BVT HOMREF but is not in the SNP TRUTH.TOTAL. Query 150 is absent from the output. |
| Agreement | yes |
| Rule 1 | (3,0,0), exact: ERROR (SNP 2 vs 3). Spurious. |
| Proposed rule | Same fix as 5a. Also decide whether such records should extend the truth window (`truth_windows` counts them today; ADR 0003). |

### Case 7a: duplicate truth record

| Field | Value |
| --- | --- |
| Fixture | `c07a_dup_truth`: truth F plus `50 A C 0/1` twice; query F plus one `50 A C 0/1` |
| Hand-worked | SNP 4/2/2 ; 3/1/0 ; 1 |
| Reasoning | Two 0/1 records at one site in a diploid sample combine to 1/1, which mismatches the query het: both truth copies FN, query FP (allele match). |
| Observed | SNP 4/3/1 ; 3/0/0 ; 0. The truth copies are kept separately: one TP, one FN. |
| Agreement | NO. Truth duplicates are not combined; each extra copy is a guaranteed FN that deflates recall. |
| Rule 1 | (4,0,0), exact, pass (pysam counts both copies too), so rule 1 cannot see this. |
| Proposed rule | Reject duplicate truth records (same CHROM, POS, REF, ALT) before hap.py, or warn. |

### Case 7b: duplicate query record

| Field | Value |
| --- | --- |
| Fixture | `c07b_dup_query`: truth F plus one `50 A C 0/1`; query F plus `50 A C 0/1` twice |
| Hand-worked | SNP 3/2/1 ; 4/2/0 ; 2 |
| Reasoning | Same combination argument: query becomes hom-alt, both query copies FP with an allele match, truth FN. |
| Observed | SNP 3/2/1 ; 3/1/0 ; 1. Query preprocessing merges the copies into one record `1/1` (BK am): one FP, FP.gt 1; truth FN (BK am). |
| Agreement | NO on QUERY.TOTAL, FP and FP.gt (merged, not counted twice). The combination to 1/1 itself was right. |
| Rule 1 | (3,0,0), exact, pass. |
| Proposed rule | Warn on duplicate query records (a caller artefact that turns a het into a hom-alt call), or reject. |

### Case 8: `*` spanning-deletion allele in the truth (truth and query identical)

| Field | Value |
| --- | --- |
| Fixture | `c08_star`: F plus `151 CATG C 0/1` and `153 T A,* 1/2` in both files |
| Hand-worked | SNP 3/3/0 ; 3/0/0 ; 0. INDEL 1/1/0 ; 1/0/0 ; 0 |
| Reasoning | `*` means "covered by the upstream deletion": the 153 record is a het SNV on the other haplotype, counted once as SNP and matched. |
| Observed | SNP 2/2/0 ; 3/1/0 ; 0 (FP.al 1). INDEL as expected. Truth 153 became `1/.` (halfcall), BD N: not assessed and not in TRUTH.TOTAL. The query copy was rewritten to `0/1 T>A` and is an FP (BK lm). |
| Agreement | NO. A correct call is an FP and the truth SNV disappears from recall. |
| Rule 1 | (2,1,1), bounds: SNP 2 within [2, 3], pass. Bounds mode hides the dropped truth record. |
| Proposed rule | Reject truth records with a `*` allele (HappyError, like symbolic ALTs). HG002 small-variant truth has none (ticket 09 note). |

### Case 8b (round 2): `*` in the query only

| Field | Value |
| --- | --- |
| Fixture | `c08b_star_query_only`: truth F plus deletion 151 and `153 T A 0/1`; query F plus deletion 151 and `153 T A,* 1/2` |
| Hand-worked | SNP 3/3/0 ; 3/0/0 ; 0. INDEL 1/1/0 ; 1/0/0 ; 0 |
| Reasoning | Uses round 1: query preprocessing turned `A,* 1/2` into `0/1 A`, which then equals the truth (not independent of hap.py). |
| Observed | Same; all TP. |
| Agreement | yes |
| Rule 1 | (3,1,0), exact, pass. |
| Proposed rule | None: `*` in a query (GATK style) is handled. |

### Case 8c (round 2): `*` in the truth only

| Field | Value |
| --- | --- |
| Fixture | `c08c_star_truth_only`: truth as case 8; query F plus deletion 151 and `153 T A 0/1` |
| Hand-worked | SNP 2/2/0 ; 3/1/0 ; 0. INDEL 1/1/0 ; 1/0/0 ; 0 |
| Reasoning | Uses round 1: the truth `*` record becomes a not-assessed half-call, so the query SNV is an FP (not independent). |
| Observed | Same (FP.al 1, BK lm). |
| Agreement | yes |
| Rule 1 | (2,1,1), bounds, pass. |
| Proposed rule | As case 8: the problem is the `*` in the truth. |

### Case 9: multi-sample query VCF

| Field | Value |
| --- | --- |
| Fixture | `c09_multisample_query`: truth F plus `50 0/1`; query samples QUERY (first: 0/1 everywhere) and OTHER (second: 1/1 at 50) |
| Hand-worked | SNP 3/3/0 ; 3/0/0 ; 0 (first sample used) |
| Reasoning | hap.py reads the first sample column. |
| Observed | SNP 3/3/0 ; 3/0/0 ; 0 |
| Agreement | yes |
| Rule 1 | (3,0,0), exact, pass. |
| Proposed rule | See 9b. |

### Case 9b (round 2): sample columns swapped

| Field | Value |
| --- | --- |
| Fixture | `c09b_multisample_query_swapped`: same genotypes, columns OTHER (first) then QUERY |
| Hand-worked | SNP 3/2/1 ; 3/1/0 ; 1 |
| Reasoning | First column used regardless of name; 1/1 against truth 0/1 is an allele match (BK am, seen in round 1 case 7b, so not fully independent). |
| Observed | SNP 3/2/1 ; 3/1/0 ; 1. Query 50 is 1/1, BK am. |
| Agreement | yes. hap.py uses the FIRST sample column, by position, silently. |
| Rule 1 | (3,0,0), exact, pass: rule 1 cannot catch a wrong sample. |
| Proposed rule | Fail fast (or warn) when the query VCF has more than one sample. Provenance already records the first sample name. |

### Case 10a: truth FILTER `.` and a non-PASS truth record

| Field | Value |
| --- | --- |
| Fixture | `c10a_truth_filters`: truth F plus `50 FILTER .` and `80 FILTER LowQual`; query F plus 50 and 80, PASS |
| Hand-worked | SNP 3/3/0 ; 4/1/0 ; 0 |
| Reasoning | htslib treats FILTER `.` as PASS; a non-PASS truth record is removed, so the query call at 80 is an FP (not UNK). |
| Observed | SNP 3/3/0 ; 4/1/0 ; 0. Truth 50 TP; truth 80 NOCALL; query 80 FP. |
| Agreement | yes |
| Rule 1 | (3,0,0), exact, pass (ours also keeps `.` and drops LowQual). |
| Proposed rule | Record in ADR 0003: FILTER `.` truth records are evaluated as PASS (window rule confirmed). Non-PASS truth sites are not excluded from precision. |

### Case 10b: query FILTER `.` and a non-PASS query record

| Field | Value |
| --- | --- |
| Fixture | `c10b_query_filters`: truth F plus 50 and 80, PASS; query F plus `50 FILTER .` and `80 FILTER LowQual` |
| Hand-worked | SNP 4/3/1 ; 3/0/0 ; 0 |
| Reasoning | `--pass-only` keeps PASS and `.`, drops LowQual, so truth 80 is FN. |
| Observed | Same. |
| Agreement | yes |
| Rule 1 | (4,0,0), exact, pass. |
| Proposed rule | Record in ADR 0002 that `--pass-only` keeps FILTER `.` query calls. |

### Case 11a: region edges, truth and query identical

| Field | Value |
| --- | --- |
| Fixture | `c11a_edges_truth_both`, BED `chr20 30 250`: SNV 20 (outside), deletion `30 TC T` (anchor 30 outside, deleted base 31 inside), SNV 100, SNV 250 (last base inside), SNV 251 (outside). Region `[30, 250)`. |
| Hand-worked | SNP 2/2/0 ; 4/0/2 ; 0. INDEL 1/1/0 ; 1/0/0 ; 0 |
| Reasoning | hap.py's default `--adjust-conf-regions` (run record `preprocessing_truth_confregions: true`) includes records that overlap the region (bcftools region semantics), so the edge rule is overlap of the REF span, not the start. |
| Observed | Same. Deletion at 30: TP and counted; 250 TP; 20 and 251 UNK on both sides. |
| Agreement | yes |
| Rule 1 | (2,0,0), exact: ERROR "INDEL truth_tp + truth_fn = 1 but the evaluation region holds 0". Spurious: the deletion starts outside but its REF span reaches inside. |
| Proposed rule | Count a truth record when its REF span `[POS-1, POS-1+len(REF))` overlaps the region (0-based half-open), once even if it touches two intervals. |

### Case 11b: truth deletion crossing the region end (both files)

| Field | Value |
| --- | --- |
| Fixture | `c11b_cross_end_both`: SNV 100, deletion `246 GAAATAA G` (deletes 247 to 252; region ends at 250). Region `[99, 250)`. |
| Hand-worked | SNP 1/1/0 ; 1/0/0 ; 0. INDEL 1/1/0 ; 1/0/0 ; 0 |
| Reasoning | REF span overlaps the region. |
| Observed | Same. |
| Agreement | yes |
| Rule 1 | (1,1,0), exact, pass (start and overlap rules agree for records starting inside). |
| Proposed rule | Covered by the overlap rule. |

### Case 11c: query-side edges

| Field | Value |
| --- | --- |
| Fixture | `c11c_edges_query_only`: truth SNVs 20, 100, 280 (window `[19, 280)`, region `[30, 250)`); query deletion `30 TC T`, SNV 100, SNV 250, SNV 251 |
| Hand-worked | SNP 1/1/0 ; 3/1/1 ; 0. INDEL 0/0/0 ; 1/1/0 ; 0 |
| Reasoning | Same overlap rule for the query: deletion 30 and SNV 250 assessed (FP); 251 UNK. |
| Observed | Same. Deletion 30 is FP with BK lm (counted in FP.al). |
| Agreement | yes |
| Rule 1 | (1,0,0), exact, pass. |
| Proposed rule | Note in ADR 0003 that query calls follow the same overlap rule (assessed if their REF span overlaps the region, else UNK). |

### Case 11d: query deletion crossing the region end

| Field | Value |
| --- | --- |
| Fixture | `c11d_cross_end_query_only`: truth as 11c; query SNV 100 and deletion 246 |
| Hand-worked | SNP 1/1/0 ; 1/0/0 ; 0. INDEL 0/0/0 ; 1/1/0 ; 0 |
| Reasoning | Overlap rule: the query deletion is assessed, FP. |
| Observed | Same (BK lm). |
| Agreement | yes |
| Rule 1 | (1,0,0), exact, pass. |
| Proposed rule | Covered. |

### Case 11e (round 2): insertion after an anchor just outside the region start

| Field | Value |
| --- | --- |
| Fixture | `c11e_ins_before_start`, both files: SNV 20, `30 T TG`, SNV 100. Region `[30, 100)`. |
| Hand-worked | SNP 1/1/0 ; 2/0/1 ; 0. INDEL 0/0/0 ; 1/0/1 ; 0 |
| Reasoning | The REF span of an insertion is its anchor `[29, 30)`, outside; the help text of `--adjust-conf-regions` also needs both flanking bases inside. Independent of round 1 results. |
| Observed | Same: the insertion is UNK on both sides. |
| Agreement | yes |
| Rule 1 | (1,0,0), exact, pass. |
| Proposed rule | Covered by the overlap rule. |

### Case 11f (round 2): insertion after the last base inside the region

| Field | Value |
| --- | --- |
| Fixture | `c11f_ins_at_end`, both files: SNV 100, `250 T TC`, SNV 280. Region `[99, 250)`. |
| Hand-worked | SNP 1/1/0 ; 2/0/1 ; 0. INDEL 1/1/0 ; 1/0/0 ; 0 |
| Reasoning | Overlap of the anchor `[249, 250)`, as for case 11a; this case separates "REF span overlap" from "both flanking bases inside" (the latter predicts UNK). |
| Observed | Same: the insertion is counted and TP although base 251 is outside. |
| Agreement | yes. The observed rule is REF-span overlap, not the "both flanks" wording of the hap.py help text. |
| Rule 1 | (1,1,0), exact, pass. |
| Proposed rule | Covered by the overlap rule. |

## Summary of surprises

- Spurious rule 1 errors with the current code: cases 5a (`./.`), 6 (`0/0`) and 11a (deletion whose anchor is outside the region start). Each would abort a valid run.
- Silent wrong results that rule 1 (exact or bounds) cannot see: truth `*` record dropped and the matching query call counted as FP (case 8); duplicate truth record counted as an extra FN (7a); query duplicates merged into one hom-alt FP (7b); truth half-call always FN (5b); wrong query sample used when it is not first (9b).
- Truth and query are handled asymmetrically: the query is decomposed (MNP, complex and mixed hetalt records split into primitives), duplicates merged and half-calls promoted to het; the truth is left as written. SNP and INDEL query_tp therefore need not equal truth_tp (case 2).
- `FP.gt` counts only same-allele, different-zygosity FPs (BK am). A partial hetalt match (1b) is a plain FP; `query_fp = fp_gt + FP.al` does not hold in general.
- Disagreements with my hand values: 1b (FP.gt), 2 (query split), 5b (half-calls), 7a and 7b (duplicates), 8 (`*`). All 6 are explained by the per-record annotations; none needed a hand value change, and none was changed.

## Pinned rule 1 (proposal), consistent with all 24 cases

A truth record counts toward rule 1 when: FILTER is PASS or `.`; its REF span `[POS-1, POS-1+len(REF))` overlaps the evaluation region; its first-sample genotype has at least one called non-reference allele. It counts once: SNP when every called alternate allele has the length of REF (SNV, hetalt SNV, MNP), INDEL otherwise (indel, mixed, complex). Records with a `*` allele are rejected upstream (case 8), so the "other" class and bounds mode are no longer needed.

Not covered by any case, so still unpinned: a multi-allelic record where only some ALT alleles are called (for example `ALT C,CT`, GT 0/1); typing is assumed to follow the called alleles. `*` with genotypes other than 1/2. Breakend ALTs. A deletion spanning a whole gap between two BED intervals. Overlapping but non-identical truth records. Engine `vcfeval` (all observations are xcmp on hap.py 0.3.15).

## Proposed code changes (not made)

1. `invariants.count_truth_records`: overlap test on `[start, stop)` instead of start-in-region (case 11a); skip records with no called non-reference allele (5a, 6); classify per record by called alleles (SNP if all called ALTs have the length of REF, else INDEL); drop the "other" class.
2. `invariants.check_rule1`: exact mode only; remove the bounds branch and the warning; provenance `rule1.mode` becomes always exact (or is removed); update spec rule 1 text.
3. `region.iter_truth_records` (or the ticket 05 symbolic check): reject truth records with a `*` allele, like symbolic ALTs (case 8). Decide breakends at the same place.
4. New fail-fast or warning checks before hap.py (in the style of `contigs.py`): duplicate truth records (7a), duplicate query records (7b), truth half-calls (5b), more than one sample in the query (9b).
5. `region.truth_windows`: decide whether records without a called non-reference allele still extend the window (ADR 0003).
6. Docs: ADR 0002 notes (FP.gt definition, phase ignored, first sample by position, query preprocessing splits and merges while the truth is left as written, `--pass-only` keeps FILTER `.`); ADR 0003 notes (REF-span overlap rule for truth and query, FILTER `.` confirmed, non-PASS truth sites still count query FPs).
7. Tests after sign-off: promote the fixtures with the signed-off values to a Docker-marked test per case, and add Docker-free tests of the new `count_truth_records` on the same fixtures with the hand counts.

## Questions for the human

1. Do you sign off the OBSERVED values as the expected values for the six cases where my hand values disagreed (1b, 2, 5b, 7a, 7b, 8), given the per-record explanations above? The hand values stay recorded in `expected_hand.tsv` either way.
2. Replace bounds mode with the exact rule above (overlap, called non-reference allele, per-record typing), or keep bounds as a fallback for the unpinned categories listed?
3. Truth `*` alleles: reject with an error, or exclude from the rule 1 count with a warning (hap.py turns the matching query call into an FP either way)?
4. Duplicate records: error or warning, separately for truth (extra FN) and query (het becomes hom-alt FP)?
5. Truth half-calls: error, warning, or accept silently?
6. Multi-sample query: error, or warning plus the first sample name in provenance (already recorded)?
7. Should truth records with `0/0` or `./.` still extend the evaluation window (ADR 0003)?
8. `fp_gt`: keep the spec wording (now confirmed as same-allele zygosity errors only) or also report `FP.al` in `summary.tsv`?
9. All observations are xcmp only; ADR 0002 still needs xcmp ratified or a move to vcfeval before ticket 07. Should these fixtures be rerun on vcfeval when that is decided?
