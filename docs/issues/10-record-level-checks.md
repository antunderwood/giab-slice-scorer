Part of: docs/spec.md
Blocked by: docs/issues/03-*.md
Labels: bio:ticket, bio:needs-human

# 10. Record-level contig and build checks

Split out of the ticket 03 review (human decision 2026-11-26: keep ticket 03 header-based).

- Stream the query and truth records once: error if a record uses a contig missing from the FASTA (headers can disagree with records, for example query records on `1` under a `chr1` header currently pass); error if no query record contig is among the evaluation-region contigs (replaces the nearly vacuous header share check); count query records on contigs with no evaluation region and warn with the count and names (silent UNK today). Alternative for indexed files: `pysam.TabixFile(query).contigs`.
- REF spot check: compare `rec.ref` of the first N PASS records of truth and query with `pysam.FastaFile(reference)`; fail above a mismatch threshold, ignoring N bases. Verifies the coordinates actually used, not the header (same-length GRCh38 variants, reheadered VCFs). Whether hap.py itself rejects or counts REF mismatches is unverified.
- Revisit the decoy, alt and HLA false rejection: a query called on hs38DH or Broad's assembly 38 reference names contigs not in the no_alt FASTA and is rejected today by the header check. Option: error only when records use missing contigs, warn for header-only extras.
- The evaluated contig list is in `provenance.json` (`region.contigs`, decided in ticket 04); extend it with the contigs seen in query records once the record pass exists.

**Independent check:** hand-written failing fixtures with expected errors (contig and REF mismatches), signed off by the human.

**Done when:** each fixture gives the expected error or warning before any container starts; the cost of a full query pass is measured on a realistic VCF.

## Added by ticket 09 (2026-11-27)

- `vcfchecks.check_query_vcf` already streams the query once (duplicates, sample count); extend that pass rather than adding a second one for the record contig checks and the REF spot check, and measure its cost on a realistic VCF.
- `siteorder.SiteOrder` keeps only the keys at the current position (constant memory) and rejects unsorted input; reuse it for any further record pass.

## Work notes (2026-11-27)

- Human decisions: header-only extra contigs (decoy, alt, HLA) warn and only records on a missing contig are an error; REF spot check with a 1% mismatch limit (exactly 1% passes), N bases ignored; cases R1 to R10 signed off, with old ticket 03 cases A, B and E changed to follow. Review follow-up (recommended options taken after "continue"): the REF sample is taken from records overlapping the evaluation region, per contig, instead of the first 1,000 in file order; real-data timing deferred to ticket 07.
- Done: `contigs.check_contigs` returns the FASTA lengths and warns for header-only extras; `check_record_contigs` (query counts from `vcfchecks.check_query_vcf`, truth windows; message gives the bcftools subset command); `check_query_region` (error if the query has records but none in the region; warning with the count outside; returns the on and off region counts); `refcheck.ref_spot_check` with `RefCheck` result (examined, skips, span sampled), REF span from POS and REF length (never INFO/END), symbolic and `*` skipped, three warnings; both results in `provenance.json` (`checks.ref_check`, `checks.query_records`, the latter also answers 'extend the evaluated contig list with the contigs seen in query records'). The header share check was removed (vacuous).
- Observation (hap.py, case c13: a PASS query record on a contig declared in the header but absent from the FASTA; hand prediction written first, sha256 prefix 7f0c720522923ee9 at 12:21:49 UTC, was non-zero exit or UNK): hap.py exits 0 and drops the record silently, no UNK, no warning. This justifies rejecting such records ourselves.
- Case map (signed off 2026-11-27): R1 header-only extra contig warns (`test_contigs.py::test_header_only_extra_contigs_in_the_query_header_only_warn`, truth variant `test_truth_header_only_extra_contigs_also_only_warn`); R2 record on a contig missing from the FASTA (`test_a_*`, `test_r2_*`); R3 truth record on a missing contig (`test_b_*`, `test_r2_truth_*`); R4 no query record on a region contig (`test_e_*`); R5 warning with count (`test_record_checks.py::test_r5_*`); R6 empty query passes (`test_r6_*`); R7 REF mismatch (`test_r7_*`, truth and query); R8 boundary 1% (`test_r8_*`); R9 first N only (`test_r9_*`); R10 provenance (`test_failure_paths.py::test_success_with_fake_docker`).
- Reviews (three axes) led to: INFO/END span fix, `RefCheck` skip counts and warnings, region sampling, provenance query counts, tests for the motivating case, truth header extras, the missing-contig guard, symbolic and END records, nothing comparable, mismatches under the limit; message and doc fixes. R7 (query) needed the truth to define a region that contains the 10 query records.
- Deviations to note: the REF check reopens each file (a second pass, bounded by 1,000 PASS records per region contig, or the whole file up to the region contig for a sorted whole-genome query: about 1.5 s per million records) instead of extending the single query pass; records on a missing contig that are non-PASS, or truth records with no called allele, are not checked (hap.py ignores them under `--pass-only`; unobserved beyond c13).
- Query pass cost: synthetic 1M-record plain VCF (37 MB, one sample): 1.5 s, constant memory (about 7 s for 5M records). Not measured on a real caller VCF; ticket 07 times it (the Done-when asked for a realistic VCF; deferral recorded and the human can reject it).
- Not done: sampling spread across the region or random positions (one contiguous block per contig); hap.py's behaviour for non-PASS records on missing contigs; query records on chr20 outside the truth window x BED region are UNK and not counted in the on-region numbers (for a WGS query against a slice they are most chr20 records).
