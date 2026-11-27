Part of: docs/spec.md
Blocked by: docs/issues/04-*.md, docs/issues/05-*.md, docs/issues/06-*.md, docs/issues/09-*.md
Labels: bio:ticket, bio:needs-human

# 07. Real run on the HG002 chr20 window

Human supplies the caller VCF (with caller, version and reference) and the GRCh38 no_alt FASTA with checksum. Run the CLI, measure time and memory against the spec targets (under 10 min, under 8 GB, unmeasured guesses), apply the plausibility bounds (SNV above 0.99, INDEL above 0.95) and record the result as counts only. No variant records in the repo or transcript.

**Independent check:** Plausibility bounds from the spec; not an exact match.

**Test that fails first:** Not code; a miss means investigate.

**Done when:** Result and measurements recorded in `docs/scoping/` or a log, counts only.

## Added from ticket 01 review

Metrics are xcmp-based (ADR 0002). Before this ticket the human must ratify xcmp or move to vcfeval; INDEL results at complex loci can differ between engines.
- Blocked by ticket 09 as well (rule 1 runs in bounds mode on real data: the slice has multi-allelic region records that hap.py's counting has not been checked against). Add 09 to the blockers when updating the header.
- Confirm that bgzip inputs work without an index on real chr20 (the ticket 05 evidence is the tiny fixtures only).
- Check that the real run passes rule 1; the independent count of the `dl/` slice (aggregates only) is SNP 2,752, indel 351, other 23 (multi-allelic) in the region.
