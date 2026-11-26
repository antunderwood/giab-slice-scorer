Part of: docs/spec.md
Blocked by: docs/issues/01-*.md
Labels: bio:ticket

# 02. Derive the evaluation region from the truth (ADR 0003)

Per truth contig, window = [min POS - 1, max(POS + len(REF) - 1)) as 0-based half-open, intersected with the BED. Write `region.bed` and report interval count and total bases. Never default to the whole BED.

**Independent check:** Hand-computed intervals on a fixture with a variant outside the BED and a deletion at the window end. Optional check on `dl/` (skipped if absent): window is chr20:85,259-1,995,502 as found in the scoping note.

**Test that fails first:** Region test fails first on the off-by-one cases (POS-1, REF length).

**Done when:** Metrics for the fixture are computed inside the derived region only.
