Part of: docs/spec.md
Blocked by: docs/issues/01-*.md
Labels: bio:ticket

# 02. Derive the evaluation region from the truth (ADR 0003)

Per truth contig, window = [min POS - 1, max(POS + len(REF) - 1)) as 0-based half-open, intersected with the BED. Write `region.bed` and report interval count and total bases. Never default to the whole BED.

**Independent check:** Hand-computed intervals on a fixture with a variant outside the BED and a deletion at the window end. Optional check on `dl/` (skipped if absent): window is chr20:85,259-1,995,502 as found in the scoping note.

**Test that fails first:** Region test fails first on the off-by-one cases (POS-1, REF length).

**Done when:** Metrics for the fixture are computed inside the derived region only.

## Added from ticket 01 review

- Reconcile the window end: ADR 0003 and GLOSSARY.md say [min POS, max POS]; the spec says [min POS - 1, max(POS + len(REF) - 1)) half-open. Align all three.
- Add BED boundary fixtures: a variant at POS 250 (inside) and 251 (outside), and an indel spanning the boundary.
- `compare()` currently uses the BED as the whole evaluation region; remove the CLI warning when this lands.

(Pointers to ticket 05 below for FILTER '.' and the region-edge straddle moved to ticket 09.)

## Work notes (2026-11-26)

- Done: `derive_region(truth, bed)` in `src/truth_compare/region.py` (pysam gives 0-based half-open start and stop), `region.bed` written to the output directory, passed to hap.py with `-f`, region logged at INFO (interval count and bases). The CLI warning was removed. Window convention aligned in ADR 0003, GLOSSARY.md and the spec.
- Hand-computed cases A to H in `tests/test_region.py` (signed off by the human; H, a BED interval only touching the window edge, was added after a surviving mutant). Real-data check on `dl/` (skipped if absent): 296 intervals, 1,792,121 bases, from an independent awk calculation.
- Fixture row Q5 (query SNV at POS 5, before the truth window) added; expected counts unchanged. With the whole BED it would be a FP (mutation checked).
- Truth records with FILTER '.' are included in the window; hap.py's treatment of '.' is unverified (ticket 05).
- Reporting of the region in `provenance.json` is done in ticket 04 (`region`: intervals, bases, contigs, windows).
- Review follow-ups done: hand case I (window end is the maximum stop, signed off by the human; kills the 'last stop' mutant), FILTER '.' pinned by a test, unsorted truth, malformed or inverted BED lines and unreadable truth VCFs raise `HappyError` with file and line, exact real-data window asserted, GLOSSARY and spec aligned, ADR 0003 accepted (decider Anthony Underwood) with caveats.
- Deferred, with reason: the BED-edge fixtures from the ticket 01 review (SNV at POS 250 inside, 251 outside, a truth deletion straddling the edge) are not tested end to end in hap.py; the hand-worked region cases cover `derive_region` only. Deferred to ticket 05 because hap.py's rule for straddling variants must be observed and signed off, and the effect is a few variants per edge (nil for this slice's totals). Spec rule 1 (truth_tp + truth_fn equals region truth count) depends on that rule, so ticket 05 pins it down.
- Open risk (human): how `truth_chr20_slice.vcf` was made is unknown; completeness check added to ticket 06.
- Beyond the ticket text: `errors.py` (split to avoid a circular import), BED header and comment lines skipped, `Interval` validation, `region.bed` in the output directory.
