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
